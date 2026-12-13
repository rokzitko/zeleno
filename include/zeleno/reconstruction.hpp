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
template<class B>
std::vector<double> moment_row(const std::vector<B> &bands, std::span<const double> levels, unsigned n) {
  std::vector<double> row;
  for (const auto &band : bands) {
    const auto &x = band.grid;
    const auto start = row.size();
    row.resize(start+x.size());
    band.panels([&](size_t j, double a, double b) {
      const Piece left{x[j-1],x[j],1.,0.,{}}, right{x[j-1],x[j],0.,1.,{}};
      row[start+j-1] += band_moment(band,left.clip(a,b),n,1.,0.).real();
      row[start+j] += band_moment(band,right.clip(a,b),n,1.,0.).real();
    });
  }
  for (double e : levels) row.push_back(std::pow(e,int(n)));
  for (double v : row) require(std::isfinite(v), "Moment constraint overflow; rescale energies");
  return row;
}

// Whiten the variables by their standard deviations and orthonormalize
// the moment rows. The dual gradient then has Lipschitz constant <= 1:
// X = projection_cone(B + Q^T lambda), gradient = target - Q X.
template<class B, class T, class Project, class Norm, class Minimum, class Inner, class Trace>
size_t reconstruct(const std::vector<B> &bands, std::span<const double> levels, std::vector<T> &values,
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
  const auto mass = moment_row(bands,levels,0);
  size_t offset = 0;
  for (const auto &b : bands) {
    b.panels([&](size_t j, double, double) {
      require(mass[offset+j-1] > 0 && mass[offset+j] > 0,"Underflow in spectral mass; rescale energies");
    });
    offset += b.grid.size();
  }
  const size_t first = std::find_if(mass.begin(),mass.end(),[](double x) { return x > 0; })-mass.begin();
  for (size_t k = 0; k < moments.size(); ++k) {
    auto row = k ? moment_row(bands,levels,k) : mass;
    // Every projected channel is a nonnegative mixture of the same basis.
    double lo = row[first]/mass[first], hi = lo;
    for (size_t i = 0; i < n; ++i) {
      if (!mass[i]) continue; // inactive knot outside a restricted band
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
        if (!mass[i]) continue;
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
  size_t index = 0;
  for (size_t b = 0; b < input.bands().size(); ++b)
    for (size_t i = 0; i < input.bands()[b].density.size(); ++i)
      record(norm(r.spectrum.bands()[b].density[i]-input.bands()[b].density[i]),index++);
  for (size_t i = 0; i < input.poles().size(); ++i)
    record(norm(r.spectrum.poles()[i].weight-input.poles()[i].weight),index++);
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
  std::vector<double> levels, values;
  auto bands = input.bands();
  for (const auto &b : bands) {
    detail::require(b.interpolation == Interpolation::linear, "Reconstruction requires linear interpolation");
    for (auto a : b.density) values.push_back(a.real());
  }
  auto poles = input.poles();
  for (auto p : poles) {
    levels.push_back(p.energy);
    values.push_back(p.weight.real());
  }
  for (auto v : moments) detail::require(std::isfinite(v), "Nonfinite moment");
  const auto steps = detail::reconstruct(bands,levels,values,moments,errors,atol,limit,
    [](auto &v) { for (double &x : v) x = std::max(detail::checked(x).real(),0.); },
    [](double v) { return std::abs(v); }, [](double v) { return v; },
    [](double a, double b) { return a*b; }, [](double v) { return v; });
  size_t index = 0;
  for (auto &b : bands) for (auto &v : b.density) v = values[index++];
  for (auto &p : poles) p.weight = values[index++];
  auto out = Spectrum::from_bands(std::move(bands),std::move(poles));
  return detail::reconstruction_report(input,std::move(out),steps,moments,errors,atol,[](Complex v) { return std::abs(v); });
}

} // namespace zeleno
