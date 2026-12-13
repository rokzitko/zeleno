// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"
#include <cstdint>
#include <future>

namespace zeleno {

namespace detail {
// Independent output coordinates; never partition a floating-point sum.
template<class F>
void parallel_points(size_t count, size_t workers, F evaluate) {
  require(workers > 0, "Expected a positive worker count");
  workers = std::min(workers,count);
  WarningBatch warnings;
  if (workers <= 1) {
    for (size_t i = 0; i < count; ++i) {
      warnings.index = i;
      evaluate(i);
    }
    warnings.flush();
    return;
  }
  std::vector<std::future<std::vector<Notice>>> tasks;
  for (size_t k = 0; k < workers; ++k)
    tasks.push_back(std::async(std::launch::async,[&,k] {
      WarningBatch local;
      for (size_t i = k; i < count; i += workers) {
        local.index = i;
        evaluate(i);
      }
      return local.take();
    }));
  for (auto &t : tasks) for (auto &n : t.get()) WarningBatch::add(std::move(n));
  warnings.flush();
}
} // namespace detail

// Immutable plan for a fixed scalar measure. Near intervals use the
// original analytic panels. A remote block is replaced by local moments
// in the variable (E-center)/radius, evaluated by Horner's rule.
class TransformPlan {
  static constexpr size_t terms = 20;
  struct Block {
    size_t first, last, right;
    double center, radius;
    std::array<Complex,terms> moment;
  };
  Spectrum spectrum_;
  std::vector<detail::Shape> shapes_;
  std::vector<Block> blocks_;
  bool real_ = true;

  size_t build(size_t first, size_t last) {
    const auto &x = spectrum_.grid();
    const auto &y = spectrum_.density();
    const double c = std::midpoint(x[first],x[last]), r = std::max(c-x[first],x[last]-c);
    Block node{first,last,0,c,r,{}};
    // Twelve Gauss-Legendre nodes integrate degree 23; the highest
    // product here has degree 19+3. Use local coordinates on thin panels.
    constexpr double u[]{.125233408511468915,.367831498998180194,.587317954286617447,
                         .769902674194304687,.904117256370474857,.981560634246719251};
    constexpr double w[]{.249147045813402785,.233492536538354809,.203167426723065922,
                         .160078328543346226,.106939325995318431,.047175336386511827};
    std::array<detail::Sum,terms> sums;
    for (size_t j = first; j < last; ++j) {
      const double h = x[j+1]-x[j];
      for (size_t p = 0; p < 6; ++p)
        for (double sign : {-1.,1.}) {
          const double t = (1+sign*u[p])*.5;
          const double v = ((x[j]-c)+h*t)/r;
          Complex a = detail::interpolate(y[j],y[j+1],shapes_[j],t,1-t)*(h*(.5*w[p]));
          for (auto &s : sums) { s += a; a *= v; }
        }
    }
    for (size_t k = 0; k < terms; ++k) node.moment[k] = sums[k].value();
    const size_t index = blocks_.size();
    blocks_.push_back(node);
    if (last-first > 8) {
      const size_t mid = std::midpoint(first,last);
      build(first,mid);
      const auto right = build(mid,last);
      blocks_[index].right = right;
    }
    return index;
  }

  void visit(size_t index, Complex z, detail::Sum &sum) const {
    const auto &node = blocks_[index];
    const Complex delta = z-node.center;
    if (node.radius <= std::abs(delta)/8) {
      const Complex ratio = node.radius/delta;
      Complex series = node.moment.back();
      for (size_t k = terms-1; k > 0; --k) series = node.moment[k-1]+ratio*series;
      sum += series/delta;
    } else if (node.right) {
      visit(index+1,z,sum);
      visit(node.right,z,sum);
    } else {
      const auto &x = spectrum_.grid();
      const auto &y = spectrum_.density();
      for (size_t j = node.first; j < node.last; ++j)
        sum += detail::panel(x[j],x[j+1],y[j],y[j+1],shapes_[j],z,0,0.);
    }
  }

public:
  explicit TransformPlan(Spectrum spectrum) : spectrum_(std::move(spectrum)) {
    const auto &x = spectrum_.grid();
    const auto &y = spectrum_.density();
    for (auto p : spectrum_.poles()) if (p.weight.imag() != 0) real_ = false;
    for (auto a : y) if (a.imag() != 0) real_ = false;
    const auto d = detail::slopes(x,y,spectrum_.interpolation());
    for (size_t j = 1; j < x.size(); ++j)
      shapes_.push_back(detail::shape(d,j,x[j]-x[j-1],y[j]-y[j-1]));
    if (!x.empty()) build(0,x.size()-1);
  }

  Complex operator()(Complex z) const {
    detail::require(detail::finite(z), "Nonfinite frequency");
    const auto &x = spectrum_.grid();
    if (x.empty() || z == x.front() || z == x.back()) return spectrum_(z);
    if (z.imag() == 0) z.imag(0.);
    detail::Sum sum;
    visit(0,z,sum);
    for (const auto &p : spectrum_.poles()) {
      if (p.weight == 0.) continue;
      if (p.energy == z) throw std::domain_error("Evaluation at a discrete pole");
      sum += p.weight/(z-p.energy);
    }
    return sum.value();
  }

  void evaluate_into(std::span<const Complex> z, std::span<Complex> out, size_t workers = 1) const {
    detail::require(z.size() == out.size(), "Invalid batch output size");
    const auto a = reinterpret_cast<std::uintptr_t>(z.data()), b = reinterpret_cast<std::uintptr_t>(out.data());
    detail::require(a == b || (a < b ? b-a : a-b) >= z.size_bytes(), "Partially overlapping arrays");
    detail::parallel_points(z.size(),workers,[&](size_t i) { out[i] = (*this)(z[i]); });
  }

  std::vector<Complex> evaluate(std::span<const Complex> z, size_t workers = 1) const {
    std::vector<Complex> out(z.size());
    evaluate_into(z,out,workers);
    return out;
  }

  [[deprecated("Use KramersKronigPlan with the signed imaginary part, not the spectral density")]]
  std::vector<double> kk(std::span<const double> omega, double constant = 0., size_t workers = 1,
                          KKEndpoint endpoint = KKEndpoint::physical) const {
    return signed_kk(omega,constant,workers,endpoint);
  }

private:
  friend class KramersKronigPlan;
  std::vector<double> signed_kk(std::span<const double> omega, double constant, size_t workers,
                                KKEndpoint endpoint) const {
    detail::require(real_ && std::isfinite(constant), "KK requires real spectral samples and constant");
    const auto &x = spectrum_.grid();
    std::vector<double> out(omega.size());
    detail::parallel_points(omega.size(),workers,[&](size_t i) {
      const double w = omega[i];
      Complex v;
      if (endpoint == KKEndpoint::subtracted && !x.empty() && (w == x.front() || w == x.back())) {
        auto y = spectrum_.density();
        const auto edge = w == x.front() ? y.front() : y.back();
        for (auto &a : y) a -= edge;
        v = Spectrum(x,std::move(y),spectrum_.poles(),spectrum_.interpolation())(w);
      } else v = (*this)(w);
      out[i] = detail::checked(constant-v.real()/pi).real();
    });
    return out;
  }
};

// The stored samples and masses are Im F and -pi times each residue.
class KramersKronigPlan {
  TransformPlan plan_;

public:
  KramersKronigPlan(std::vector<double> energy, std::vector<double> imaginary,
                    Interpolation interpolation = Interpolation::linear, std::vector<Pole> signed_poles = {})
      : plan_(Spectrum(std::move(energy),{imaginary.begin(),imaginary.end()},std::move(signed_poles),interpolation)) {
    detail::require(plan_.real_, "KK requires real signed pole masses");
  }

  std::vector<double> evaluate(std::span<const double> omega, double constant = 0., size_t workers = 1,
                               KKEndpoint endpoint = KKEndpoint::physical) const {
    return plan_.signed_kk(omega,constant,workers,endpoint);
  }
};

} // namespace zeleno
