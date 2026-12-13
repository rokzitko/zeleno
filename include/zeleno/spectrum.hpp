// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "hilbert.hpp"
#include <concepts>
#include <numeric>
#include <utility>

namespace zeleno {

struct Pole {
  double energy;
  Complex weight;
};

struct TailEstimate {
  Complex value;
  double truncation_bound;
};

namespace detail {
inline double tau_kernel(double e, double tau, double beta, Statistics statistics) {
  const double exponent = e >= 0 ? -tau*e : (beta-tau)*e;
  const double x = -beta*std::abs(e);
  if (statistics == Statistics::fermion) return -std::exp(exponent)/(1+std::exp(x));
  if (e == 0) throw std::domain_error("Bosonic kernel singular at zero energy");
  return std::copysign(std::exp(exponent)/(-std::expm1(x)),-e);
}

inline std::vector<double> tau_cuts(double tau, double beta) {
  require(beta > 0 && std::isfinite(beta) && tau >= 0 && tau <= beta, "Expected 0 <= tau <= beta");
  std::vector<double> cuts{-32/beta,0,32/beta};
  if (tau > 0) cuts.push_back(32/tau);
  if (tau < beta) cuts.push_back(-32/(beta-tau));
  return cuts;
}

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

// A compactly supported interpolated continuum plus discrete masses.
// The continuum is the regular part only; no pole is sampled into it.
class Spectrum {
  std::vector<double> x_;
  std::vector<Complex> density_;
  std::vector<Pole> poles_;
  Interpolation method_;
  std::vector<Complex> derivatives_;

  double radius(double origin = 0) const {
    double r = x_.empty() ? 0 : std::max(std::abs(x_.front()-origin),std::abs(x_.back()-origin));
    for (const auto &p : poles_) if (p.weight != 0.) r = std::max(r,std::abs(p.energy-origin));
    return r;
  }

  Complex scaled_moment(unsigned n, double unit, double origin = 0) const {
    detail::Sum sum;
    for (const auto &p : poles_)
      if (p.weight != 0.) sum += p.weight*std::pow((p.energy-origin)/unit,int(n));
    sum += detail::continuum_moment(x_,density_,derivatives_,n,unit,origin);
    return sum.value();
  }

  template<class Kernel>
  Complex thermal(const Kernel &kernel, std::vector<double> cuts, double atol) const {
    detail::require(atol > 0 && std::isfinite(atol), "Invalid absolute tolerance");
    detail::check_spacing(x_,false);
    detail::Sum sum;
    for (const auto &p : poles_) if (p.weight != 0.) sum += p.weight*kernel(p.energy);
    std::sort(cuts.begin(), cuts.end());
    const double budget = atol/double(x_.size()+cuts.size()+1);
    for (size_t j = 1; j < x_.size(); ++j) {
      const double h = x_[j]-x_[j-1];
      const auto s = detail::shape(derivatives_,j,h,density_[j]-density_[j-1]);
      const auto piece = [&](double a, double b) {
        // Integrate in the local coordinate even if there is no representable
        // energy between a and b. Retain the distance to a Bose zero explicitly.
        const double width = b-a;
        return detail::integrate([&](double u) {
          const double t = std::fma(u,width,a-x_[j-1])/h;
          const double v = std::fma(1-u,width,x_[j]-b)/h;
          const auto y = detail::interpolate(density_[j-1],density_[j],s,t,v);
          return (width*y)*kernel(std::lerp(a,b,u));
        },0.,1.,budget);
      };
      double a = x_[j-1];
      for (double c : cuts) if (a < c && c < x_[j]) {
        sum += piece(a,c);
        a = c;
      }
      sum += piece(a,x_[j]);
    }
    return sum.value();
  }

public:
  explicit Spectrum(std::vector<double> x = {}, std::vector<Complex> density = {}, std::vector<Pole> poles = {},
                    Interpolation interpolation = Interpolation::linear)
      : x_(std::move(x)), density_(std::move(density)), poles_(std::move(poles)), method_(interpolation) {
    if (!x_.empty() || !density_.empty()) detail::check_table(x_, density_);
    derivatives_ = detail::slopes(x_,density_,method_);
    for (const auto &p : poles_)
      detail::require(std::isfinite(p.energy) && detail::finite(p.weight), "Nonfinite pole");
  }
  // Constrain the real overload so brace-initialized densities and {} still
  // select the original complex constructor without ambiguity.
  template<std::same_as<double> T>
  Spectrum(std::vector<double> x, const std::vector<T> &density, std::vector<Pole> poles = {},
           Interpolation interpolation = Interpolation::linear)
      : Spectrum(std::move(x),std::vector<Complex>(density.begin(),density.end()),std::move(poles),interpolation) {}

  static Spectrum from_poles(std::vector<Pole> poles) { return Spectrum({}, {}, std::move(poles)); }
  static Spectrum from_density(std::vector<double> energy, std::vector<Complex> density,
                               Interpolation interpolation = Interpolation::linear) {
    return Spectrum(std::move(energy),std::move(density),{},interpolation);
  }
  template<std::same_as<double> T>
  static Spectrum from_density(std::vector<double> energy, const std::vector<T> &density,
                               Interpolation interpolation = Interpolation::linear) {
    return Spectrum(std::move(energy),density,{},interpolation);
  }
  static Spectrum from_imaginary_part(std::vector<double> energy, std::vector<double> imaginary,
                                      Interpolation interpolation = Interpolation::linear) {
    for (auto &v : imaginary) v /= -pi;
    return Spectrum(std::move(energy),imaginary,{},interpolation);
  }

  const auto &grid() const { return x_; }
  const auto &density() const { return density_; }
  const auto &poles() const { return poles_; }
  Interpolation interpolation() const { return method_; }

  Complex continuum(double e) const {
    detail::require(std::isfinite(e), "Nonfinite interpolation argument");
    if (x_.empty() || e < x_.front() || e > x_.back()) return 0.;
    const size_t j = std::lower_bound(x_.begin(),x_.end(),e)-x_.begin();
    if (x_[j] == e) return density_[j];
    detail::check_zero_panel(x_[j-1],x_[j]);
    const double h = x_[j]-x_[j-1];
    const auto s = detail::shape(derivatives_,j,h,density_[j]-density_[j-1]);
    return detail::interpolate(density_[j-1],density_[j],s,(e-x_[j-1])/h,(x_[j]-e)/h);
  }

  // Change only the numerator. In particular retain the original knot
  // spacings and z-E even when the origin is far from a cluster of knots.
  Complex weighted_about(Complex z, unsigned order, double origin) const {
    detail::require(detail::finite(z) && std::isfinite(origin), "Nonfinite frequency or energy origin");
    detail::require(order <= 2, "Energy weighting supports powers 0, 1 and 2");
    if (order == 1 && !poles_.empty() && std::abs(z-origin)/2 > radius(origin))
      return detail::checked((moment_about(1,origin)+weighted_about(z,2,origin))/(z-origin));
    detail::Sum sum;
    if (!x_.empty()) sum += detail::transform(x_,density_,derivatives_,z,order,origin);
    double distance = std::numeric_limits<double>::infinity();
    for (auto [e,w] : poles_) {
      if (w == 0.0 || (e == origin && order > 0)) continue;
      if (z == e) throw std::domain_error("Evaluation at a discrete pole");
      distance = std::min(distance,std::abs(e-z.real()));
      for (unsigned k = 0; k < order; ++k) w *= e-origin;
      sum += w/(z-e);
    }
    detail::check_gap(x_,density_,z,distance);
    return sum.value();
  }

  Complex weighted(Complex z, unsigned order) const { return weighted_about(z,order,0.); }
  Complex operator()(Complex z) const { return weighted(z,0); }
  std::vector<Complex> operator()(std::span<const Complex> z) const {
    return detail::sample(z,[this](Complex v) { return (*this)(v); });
  }
  std::vector<Complex> operator()(std::span<const double> omega) const {
    return detail::sample(omega,[this](double w) { return (*this)(w); });
  }

  Complex moment_about(unsigned n, double origin) const {
    detail::require(std::isfinite(origin), "Nonfinite energy origin");
    detail::require(n <= 32, "Moment order must be at most 32");
    return scaled_moment(n,1.,origin);
  }

  Complex moment(unsigned n) const { return moment_about(n,0.); }

  // Finite geometric series for a known compact measure. Bound the total
  // variation componentwise since Steffen acts separately on Re and Im.
  TailEstimate tail(Complex z, unsigned terms) const {
    const double r = radius(), magnitude = std::abs(z);
    detail::require(terms > 0 && terms <= 33, "Expected 1 to 33 tail terms");
    detail::require(std::isfinite(magnitude) && magnitude > r, "Tail requires |z| outside the spectral support");
    if (r == 0) return {(*this)(z),0.};
    detail::Sum mass;
    for (const auto &p : poles_) mass += std::abs(p.weight);
    for (size_t j = 1; j < x_.size(); ++j) {
      const auto a = density_[j-1], b = density_[j];
      mass += (x_[j]-x_[j-1])*std::hypot(std::max(std::abs(a.real()),std::abs(b.real())),
                                         std::max(std::abs(a.imag()),std::abs(b.imag())));
    }
    Complex result = 0;
    for (unsigned k = terms; k > 0; --k) result = scaled_moment(k-1,r)+(r/z)*result;
    const double bound = mass.value().real()/(magnitude-r)*std::pow(r/magnitude,int(terms));
    return {detail::checked(result/z),detail::checked(bound).real()};
  }

  Complex occupation(double temperature, double atol = 1e-11) const {
    detail::require(temperature >= 0 && std::isfinite(temperature), "Invalid temperature");
    if (temperature == 0) {
      detail::require(atol > 0 && std::isfinite(atol), "Invalid absolute tolerance");
      detail::check_spacing(x_,false);
      detail::Sum sum;
      for (const auto &p : poles_) sum += p.weight*fermi(p.energy,0.);
      for (size_t j = 1; j < x_.size() && x_[j-1] < 0; ++j) {
        const double h = x_[j]-x_[j-1], width = std::min(x_[j],0.)-x_[j-1];
        const auto l = density_[j-1], r = density_[j];
        const auto s = detail::shape(derivatives_,j,h,r-l);
        // Primitive of the cubic correction t(1-t)[(1-t)l+t*r].
        const double t = width/h;
        sum += width*((1-t/2)*l+(t/2)*r+t*((.5-t*(2./3-t/4))*s.l+t*(1./3-t/4)*s.r));
      }
      return sum.value();
    }
    const double width = 32*temperature;
    return thermal([=](double e) { return fermi(e,temperature); }, {-width,0,width}, atol);
  }

  // Fermionic G(tau) with one-sided endpoint values at 0+ and beta-.
  Complex imaginary_time(double tau, double beta, double atol = 1e-11) const {
    const auto kernel = [=](double e) { return detail::tau_kernel(e,tau,beta,Statistics::fermion); };
    return thermal(kernel,detail::tau_cuts(tau,beta),atol);
  }
  std::vector<Complex> imaginary_time(std::span<const double> tau, double beta, double atol = 1e-11) const {
    return detail::sample(tau,[&](double t) { return imaginary_time(t,beta,atol); });
  }

  // The commutator spectrum omits the degenerate, time-independent
  // correlation. Its weight is specified separately, before the minus sign.
  Complex boson_time(double tau, double beta, Complex static_weight = 0., double atol = 1e-11) const {
    detail::require(detail::finite(static_weight), "Nonfinite static bosonic weight");
    if (!x_.empty() && x_.front() <= 0 && x_.back() >= 0)
      detail::require(std::binary_search(x_.begin(),x_.end(),0.) && continuum(0.) == 0.,
                      "Bosonic continuum needs an explicit zero-density knot at zero");
    const auto kernel = [=](double e) { return detail::tau_kernel(e,tau,beta,Statistics::boson); };
    return detail::checked(thermal(kernel,detail::tau_cuts(tau,beta),atol)-static_weight);
  }
  std::vector<Complex> boson_time(std::span<const double> tau, double beta, Complex static_weight = 0.,
                                  double atol = 1e-11) const {
    return detail::sample(tau,[&](double t) { return boson_time(t,beta,static_weight,atol); });
  }
};

} // namespace zeleno
