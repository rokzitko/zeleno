// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "hilbert.hpp"
#include <numeric>
#include <utility>

namespace zeleno {

struct Pole {
  double energy;
  Complex weight;
};

namespace detail {
// Gauss-Kronrod (7,15), using the embedded difference as an error estimate.
template<class F>
Complex integrate(const F &f, double a, double b, double atol, int depth = 32) {
  constexpr double x[] = {0.9914553711208126, 0.9491079123427585, 0.8648644233597691, 0.7415311855993944,
                          0.5860872354676911, 0.4058451513773972, 0.2077849550078985};
  constexpr double wk[] = {0.02293532201052922, 0.06309209262997855, 0.1047900103222502, 0.1406532597155259,
                           0.1690047266392679, 0.1903505780647854, 0.2044329400752989, 0.2094821410847278};
  constexpr double wg[] = {0.1294849661688697, 0.2797053914892766, 0.3818300505051189, 0.4179591836734694};
  const double m = std::midpoint(a,b), h = (b-a)/2;
  const Complex fm = f(m);
  Complex k = wk[7]*fm, g = wg[3]*fm;
  for (int j = 0; j < 7; ++j) {
    const Complex pair = f(m-h*x[j]) + f(m+h*x[j]);
    k += wk[j]*pair;
    if (j%2) g += wg[j/2]*pair;
  }
  if (std::abs(h*(k-g)) <= atol) return checked(h*k);
  if (!depth || m == a || m == b) throw std::runtime_error("Thermal integration did not converge");
  return integrate(f,a,m,atol/2,depth-1) + integrate(f,m,b,atol/2,depth-1);
}
} // namespace detail

// A compactly supported, piecewise-linear continuum plus discrete masses.
// The continuum is the regular part only; no pole is sampled into it.
class Spectrum {
  std::vector<double> x_;
  std::vector<Complex> density_;
  std::vector<Pole> poles_;

  template<class Kernel>
  Complex thermal(const Kernel &kernel, std::vector<double> cuts, double atol) const {
    detail::require(atol > 0 && std::isfinite(atol), "Invalid absolute tolerance");
    detail::Sum sum;
    for (const auto &p : poles_) sum += p.weight*kernel(p.energy);
    std::sort(cuts.begin(), cuts.end());
    const double budget = atol/double(x_.size()+cuts.size()+1);
    for (size_t j = 1; j < x_.size(); ++j) {
      const auto f = [&](double e) {
        const double t = (e-x_[j-1])/(x_[j]-x_[j-1]);
        return ((1-t)*density_[j-1]+t*density_[j])*kernel(e);
      };
      double a = x_[j-1];
      for (double c : cuts) if (a < c && c < x_[j]) {
        sum += detail::integrate(f,a,c,budget);
        a = c;
      }
      sum += detail::integrate(f,a,x_[j],budget);
    }
    return sum.value();
  }

public:
  explicit Spectrum(std::vector<double> x = {}, std::vector<Complex> density = {}, std::vector<Pole> poles = {})
      : x_(std::move(x)), density_(std::move(density)), poles_(std::move(poles)) {
    if (!x_.empty() || !density_.empty()) detail::check_table(x_, density_);
    for (const auto &p : poles_)
      detail::require(std::isfinite(p.energy) && detail::finite(p.weight), "Nonfinite pole");
  }
  const auto &grid() const { return x_; }
  const auto &density() const { return density_; }
  const auto &poles() const { return poles_; }

  Complex operator()(Complex z) const {
    detail::require(detail::finite(z), "Nonfinite frequency");
    detail::Sum sum;
    if (!x_.empty()) sum += detail::transform(x_,density_,z);
    for (auto [e,w] : poles_) {
      if (w == 0.0) continue;
      if (z == e) throw std::domain_error("Evaluation at a discrete pole");
      sum += w/(z-e);
    }
    return sum.value();
  }

  // Integrate E^n times the interpolant in its local Bernstein basis.
  Complex moment(unsigned n) const {
    detail::require(n <= 32, "Moment order must be at most 32");
    detail::Sum sum;
    for (const auto &p : poles_) sum += p.weight*std::pow(p.energy,int(n));
    for (size_t j = 1; j < x_.size(); ++j) {
      const double a = x_[j-1], b = x_[j];
      const double scale = (b-a)/double((n+1)*(n+2));
      for (unsigned k = 0; k <= n; ++k)
        sum += scale*std::pow(a,int(n-k))*std::pow(b,int(k))*
               (double(n+1-k)*density_[j-1]+double(k+1)*density_[j]);
    }
    return sum.value();
  }

  Complex occupation(double temperature, double atol = 1e-11) const {
    detail::require(temperature >= 0 && std::isfinite(temperature), "Invalid temperature");
    const double width = 32*temperature;
    return thermal([=](double e) { return fermi(e,temperature); }, {-width,0,width}, atol);
  }

  // Fermionic G(tau) with one-sided endpoint values at 0+ and beta-.
  Complex imaginary_time(double tau, double beta, double atol = 1e-11) const {
    detail::require(beta > 0 && std::isfinite(beta) && tau >= 0 && tau <= beta, "Expected 0 <= tau <= beta");
    const auto kernel = [=](double e) {
      const double exponent = e >= 0 ? -tau*e : (beta-tau)*e;
      return -std::exp(exponent)/(1+std::exp(-beta*std::abs(e)));
    };
    std::vector<double> cuts{-32/beta,0,32/beta};
    if (tau > 0) cuts.push_back(32/tau);
    if (tau < beta) cuts.push_back(-32/(beta-tau));
    return thermal(kernel,std::move(cuts),atol);
  }
};

} // namespace zeleno
