// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"
#include <type_traits>

namespace zeleno {

template<class Measure>
struct Reconstruction {
  Measure spectrum;
  size_t iterations;
  double chi_square, max_pull;
  std::vector<double> moment_errors;
};

namespace detail {
// Columns correspond to linear hat functions, then discrete unit masses.
inline std::vector<double> moment_row(std::span<const double> x, std::span<const double> levels, unsigned n) {
  std::vector<double> row(x.size());
  for (size_t j = 1; j < x.size(); ++j) {
    const double h = (x[j]-x[j-1])/double((n+1)*(n+2));
    for (unsigned k = 0; k <= n; ++k) {
      const double v = h*std::pow(x[j-1],int(n-k))*std::pow(x[j],int(k));
      row[j-1] += (n+1-k)*v;
      row[j] += (k+1)*v;
    }
  }
  for (double e : levels) row.push_back(std::pow(e,int(n)));
  for (double v : row) require(std::isfinite(v), "Moment constraint overflow; rescale energies");
  return row;
}

// Whiten the variables by their standard deviations and orthonormalize
// the moment rows. The dual gradient then has Lipschitz constant <= 1:
// X = projection_cone(B + Q^T lambda), gradient = target - Q X.
template<class T, class Project, class Norm, class Minimum, class Inner, class Trace>
size_t reconstruct(std::span<const double> x, std::span<const double> levels, std::vector<T> &values,
                   std::span<const T> moments, std::span<const double> errors, double atol, size_t limit,
                   Project project, Norm norm, Minimum minimum, Inner inner, Trace trace) {
  const size_t n = values.size();
  require(n && !moments.empty() && moments.size() <= 9 && moments.size() <= n,
          "Expected 1 to 9 independent moment constraints");
  require(atol > 0 && std::isfinite(atol) && limit > 0, "Invalid reconstruction controls");
  require(errors.empty() || errors.size() == n, "Expected one uncertainty per knot and pole");
  std::vector<double> scale(n,1.);
  if (!errors.empty()) std::copy(errors.begin(),errors.end(),scale.begin());
  for (double s : scale) require(s > 0 && std::isfinite(s), "Expected finite positive uncertainties");
  const double largest = *std::max_element(scale.begin(),scale.end());
  for (auto &s : scale) {
    s /= largest;
    require(s > 0, "Unrepresentable uncertainty ratio");
  }
  const T zero = 0.*moments[0];
  std::vector<std::vector<double>> q, physical;
  std::vector<T> targets;
  const auto mass = moment_row(x,levels,0);
  for (auto v : mass) require(v > 0, "Underflow in spectral mass; rescale energies");
  for (size_t k = 0; k < moments.size(); ++k) {
    auto row = moment_row(x,levels,k);
    // Every projected channel is a nonnegative mixture of the same basis.
    double lo = row[0]/mass[0], hi = lo;
    for (size_t i = 0; i < n; ++i) {
      lo = std::min(lo,row[i]/mass[i]);
      hi = std::max(hi,row[i]/mass[i]);
      row[i] *= scale[i];
    }
    // At an extremal moment the difference can be zero to working
    // precision. Estimate roundoff from its two terms before cancellation.
    const double eps = 64*std::numeric_limits<double>::epsilon();
    const auto slack = [&](double a) { return eps*(norm(moments[k])+std::abs(a)*norm(moments[0])); };
    if (k == 0) require(minimum(moments[0]) >= -eps*norm(moments[0]), "Incompatible normalization: negative spectral mass");
    else require(minimum(moments[k]-lo*moments[0]) >= -slack(lo) && minimum(hi*moments[0]-moments[k]) >= -slack(hi),
                 "Incompatible moment outside the attainable spectral range");
    physical.push_back(row);
    T target = moments[k];
    const auto length = [&] {
      double r = 0.;
      for (auto a : row) r = std::hypot(r,a);
      return r;
    };
    const double initial = length();
    for (int pass = 0; pass < 2; ++pass)
      for (size_t j = 0; j < k; ++j) {
        Sum dot;
        for (size_t i = 0; i < n; ++i) dot += row[i]*q[j][i];
        const double a = dot.value().real();
        for (size_t i = 0; i < n; ++i) row[i] -= a*q[j][i];
        target -= a*targets[j];
      }
    const double r = length();
    require(std::isfinite(r) && r > 64*std::numeric_limits<double>::epsilon()*initial,
            "Rank-deficient moment constraints");
    for (auto &a : row) a /= r;
    q.push_back(std::move(row));
    targets.push_back(target/r);
  }
  if (norm(moments[0]) == 0.) {
    std::fill(values.begin(),values.end(),zero);
    return 1;
  }
  std::vector<T> base = values, dual(q.size(),zero), gradient(q.size(),zero);
  for (size_t i = 0; i < n; ++i) base[i] /= scale[i];
  for (size_t step = 0; step < limit; ++step) {
    values = base;
    for (size_t k = 0; k < q.size(); ++k)
      for (size_t i = 0; i < n; ++i) values[i] += q[k][i]*dual[k];
    project(values);
    double worst = 0.;
    for (size_t k = 0; k < q.size(); ++k) {
      T residual = targets[k];
      T difference = moments[k];
      for (size_t i = 0; i < n; ++i) {
        residual -= q[k][i]*values[i];
        difference -= physical[k][i]*values[i];
      }
      worst = std::max(worst,checked(norm(difference)).real()/std::max(1.,norm(moments[k])));
      gradient[k] = residual;
      if constexpr (std::is_same_v<T,double>) {
        if (q.size() == 1) {
          // The mass as a function of its multiplier is convex and
          // piecewise linear. Use its active slope: a clipped noisy bin
          // must not set the step size for the remaining precise bins.
          Sum slope;
          double first = std::numeric_limits<double>::infinity();
          for (size_t i = 0; i < n; ++i) {
            if (values[i] > 0) slope += q[0][i]*q[0][i];
            if (q[0][i] > 0) first = std::min(first,-base[i]/q[0][i]);
          }
          const double active = slope.value().real();
          dual[0] = active > 0 ? dual[0]+residual/active : first+targets[0];
          continue;
        }
      }
      dual[k] += residual;
    }
    if (worst <= atol) {
      for (size_t i = 0; i < n; ++i) values[i] *= scale[i];
      return step+1;
    }
    if (step%16 == 15 && q.size() > 1) {
      // Separation certificate for jointly impossible targets. For any
      // direction D, <D,target> is bounded above by Tr(M0) times the
      // largest eigenvalue of (Q^T D)_i per unit mass over all columns.
      double lhs = 0., magnitude = 0., bound = -std::numeric_limits<double>::infinity();
      for (size_t k = 0; k < q.size(); ++k) {
        lhs += inner(gradient[k],targets[k]);
        magnitude += norm(gradient[k])*norm(targets[k]);
      }
      const double total = trace(moments[0]);
      for (size_t i = 0; i < n; ++i) {
        T negative = zero;
        double scale = 0.;
        for (size_t k = 0; k < q.size(); ++k) {
          negative -= q[k][i]*gradient[k];
          scale += std::abs(q[k][i])*norm(gradient[k]);
        }
        bound = std::max(bound,-minimum(negative)/physical[0][i]);
        magnitude = std::max(magnitude,scale*total/physical[0][i]);
        if (bound*total >= lhs) break;
      }
      require(lhs-bound*total <= 1024*std::numeric_limits<double>::epsilon()*magnitude,
              "Incompatible joint moment constraints");
    }
  }
  throw std::runtime_error("Moment projection did not converge; check feasibility, scales and iteration limit");
}

template<class Measure, class T, class Norm>
Reconstruction<Measure> reconstruction_report(const Measure &input, Measure output, size_t steps,
    std::span<const T> targets, std::span<const double> errors, double atol, Norm norm) {
  Reconstruction<Measure> r{std::move(output),steps,0.,0.,{}};
  Sum chi;
  auto record = [&](double delta, size_t i) {
    const double pull = delta/(errors.empty() ? 1. : errors[i]);
    chi += pull*pull;
    r.max_pull = std::max(r.max_pull,pull);
  };
  for (size_t i = 0; i < input.density().size(); ++i)
    record(norm(r.spectrum.density()[i]-input.density()[i]),i);
  for (size_t i = 0; i < input.poles().size(); ++i)
    record(norm(r.spectrum.poles()[i].weight-input.poles()[i].weight),i+input.density().size());
  r.chi_square = chi.value().real();
  for (size_t k = 0; k < targets.size(); ++k) {
    r.moment_errors.push_back(checked(norm(r.spectrum.moment(k)-targets[k])).real());
    if (r.moment_errors.back() > atol*std::max(1.,norm(targets[k])))
      throw std::runtime_error("Reconstructed moment lost precision; rescale energies or relax the requested accuracy");
  }
  return r;
}
} // namespace detail

inline Reconstruction<Spectrum> reconstruct_spectrum(const Spectrum &input, std::span<const double> moments,
    std::span<const double> errors = {}, double atol = 1e-11, size_t limit = 10000) {
  detail::require(input.interpolation() == Interpolation::linear, "Reconstruction requires linear interpolation");
  std::vector<double> levels, values;
  for (auto a : input.density()) values.push_back(a.real());
  auto poles = input.poles();
  for (auto p : poles) {
    levels.push_back(p.energy);
    values.push_back(p.weight.real());
  }
  for (auto v : moments) detail::require(std::isfinite(v), "Nonfinite moment");
  const auto steps = detail::reconstruct(input.grid(),levels,values,moments,errors,atol,limit,
    [](auto &v) { for (double &x : v) x = std::max(detail::checked(x).real(),0.); },
    [](double v) { return std::abs(v); }, [](double v) { return v; },
    [](double a, double b) { return a*b; }, [](double v) { return v; });
  const auto n = input.grid().size();
  for (size_t i = 0; i < poles.size(); ++i) poles[i].weight = values[n+i];
  Spectrum out(input.grid(),std::vector<Complex>(values.begin(),values.begin()+n),std::move(poles));
  return detail::reconstruction_report(input,std::move(out),steps,moments,errors,atol,[](Complex v) { return std::abs(v); });
}

} // namespace zeleno
