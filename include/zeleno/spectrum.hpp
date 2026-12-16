// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "adaptive.hpp"
#include <concepts>
#include <numeric>
#include <queue>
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
std::pair<Complex,double> kronrod(const F &f, double a, double b) {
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
  return {checked(h*k),std::abs(checked(h*(k-g)))};
}

template<class F>
Complex integrate(const F &f, double a, double b, double atol, int depth = 32) {
  const auto [v,error] = kronrod(f,a,b);
  if (error <= atol) return v;
  const double m = std::midpoint(a,b);
  if (!depth || m == a || m == b) throw std::runtime_error("Thermal integration did not converge");
  return integrate(f,a,m,atol/2,depth-1) + integrate(f,m,b,atol/2,depth-1);
}

// For a general kernel a single cusp can dominate the panel error.
// Halving the budget along with the width would demand an increasingly
// accurate local average where the derivative diverges. Refine the largest
// error until the sum of the estimates fits the original panel budget.
template<class F>
Complex kernel_integral(const F &f, double atol) {
  struct Part {
    double l, r;
    Complex value;
    double error;
    bool operator<(const Part &other) const { return error < other.error; }
  };
  const auto [v,err] = kronrod(f,0.,1.);
  if (err <= atol) return v;
  std::priority_queue<Part> parts;
  parts.push({0.,1.,v,err});
  Sum integral, error;
  integral += v;
  error += err;
  while (error.value().real() > atol) {
    const auto p = parts.top();
    const double m = std::midpoint(p.l,p.r);
    if (m == p.l || m == p.r || parts.size() >= 65536)
      throw std::runtime_error("Kernel integration did not converge; supply cuts at sharp features");
    parts.pop();
    integral += -p.value;
    error += -p.error;
    auto add = [&](double l, double r) {
      const auto [value,e] = kronrod(f,l,r);
      parts.push({l,r,value,e});
      integral += value;
      error += e;
    };
    add(p.l,m);
    add(m,p.r);
  }
  return integral.value();
}

// A quadrature point can round to a discontinuity, particularly for a
// double-exponential rule near a power-law singularity. Use the one-sided
// value for the continuum only; a pole always samples its exact energy.
inline double interior(double e, double a, double b) {
  if (e == a || e == b) {
    const double x = std::nextafter(e,e == a ? b : a);
    if (a < x && x < b) return x;
  }
  return e;
}

// Near a soft knot the two O(1) parts of the transform can cancel,
// leaving only the variation on a scale much smaller than a panel.
// The divided transform below requires the knot to be a zero of every
// incident density, with no other knot or pole in the local interval.
inline std::optional<double> nearby_node(std::span<const Band> bands, std::span<const Pole> poles, Complex z,
                                         bool include_node = false) {
  const auto soft = [](const Band &b, size_t j) {
    // At a very weak onset, splitting off G(e) would instead introduce
    // cancellation between two large terms proportional to 1/p.
    const bool endpoint = !j || j+1 == b.grid.size();
    const double power = endpoint ? (!j ? b.left_power : b.right_power) : 0.;
    return power+(b.density[j] == 0. ? 1. : 0.) >= .01;
  };
  for (const auto &band : bands) {
    const auto &x = band.grid;
    if (std::abs(z.imag()) >= 1e-4*(x.back()-x.front())) continue;
    size_t i = std::lower_bound(x.begin(),x.end(),z.real())-x.begin();
    if (i && (i == x.size() || z.real()-x[i-1] < x[i]-z.real())) --i;
    const double e = x[i], d = std::abs(z-e);
    if ((!d && !include_node) || e < band.window.first || e > band.window.second ||
        (i && d >= 1e-4*(e-x[i-1])) || (i+1 < x.size() && d >= 1e-4*(x[i+1]-e))) continue;
    if (!soft(band,i) || (band.density[i] == 0. && (!i || band.density[i-1] == 0.) &&
        (i+1 == x.size() || band.density[i+1] == 0.))) continue;
    for (const auto &p : poles) if (p.weight != 0. && (p.energy == e || std::abs(p.energy-e) < 4*d)) return {};
    for (const auto &b : bands) {
      const auto [l,r] = b.window;
      if (e < l-4*d || e > r+4*d) continue;
      const auto &grid = b.grid;
      const size_t j = std::lower_bound(grid.begin(),grid.end(),e)-grid.begin();
      if (e < l || e > r || j == grid.size() || grid[j] != e || b.marginal()) return {};
      if ((j && l < e && e-std::max(l,grid[j-1]) < 4*d) ||
          (j+1 < grid.size() && e < r && std::min(r,grid[j+1])-e < 4*d)) return {};
      if (!soft(b,j)) return {};
    }
    return e;
  }
  return {};
}

// [G(z)-G(e)]/(z-e) without subtracting nearly equal numbers. Divide
// the polynomial or the power-law weight by E-e on incident panels.
inline Complex deflated(std::span<const Band> bands, std::span<const Pole> poles, double e, Complex z,
                        Complex subtract = 0.) {
  Sum total;
  for (auto p : poles) if (p.weight != 0.) total += p.weight/(p.energy-e)/(z-p.energy);
  for (const auto &b : bands) {
    const auto d = slopes(b.grid,b.density,b.interpolation);
    b.panels([&](size_t j, double l, double u) {
      if (b.density[j-1] == subtract && b.density[j] == subtract) return;
      auto p = piece(b,d,j,l,u);
      p.l -= subtract;
      p.r -= subtract;
      if (l != e && u != e) {
        total += band_integral(b,p,[&](double t, double v) {
          return t < v ? 1./((l-e)+t)/((z-l)-t) : 1./((u-e)-v)/((z-u)+v);
        });
      } else if ((l == e ? p.l : p.r) == 0.) {
        const auto h = u-l;
        const auto c = (p.s.r-p.s.l)/h;
        if (l == e) p = {l,u,(p.r+p.s.l)/h,p.r/h,{c,c}};
        else p = {l,u,-p.l/h,-(p.l+p.s.r)/h,{c,c}};
        total += band_transform(b,p,z,0,0.);
      } else {
        Band t({b.grid.front(),b.grid.back()},{1.,1.},b.left_power,b.right_power,
               Interpolation::linear,{},b.left_log,b.right_log);
        if (l == e) --t.left_power;
        else --t.right_power;
        require(t.onset(l == e) > -1,"Unresolved soft onset exponent");
        total += (l == e ? 1. : -1.)*band_transform(t,p,z,0,0.);
      }
    });
  }
  return total.value();
}
} // namespace detail

// A sum of independently interpolated bands and discrete masses.
class Spectrum {
  using Parts = detail::Parts<Band,Pole>;
  Parts parts_;
  std::vector<std::vector<Complex>> slopes_;
  Interpolation empty_method_ = Interpolation::linear;

  // Deduction keeps this overload out of calls such as Spectrum({},{}).
  template<std::same_as<Parts> Data>
  explicit Spectrum(Data data, Interpolation method)
      : parts_(std::move(data)), empty_method_(method) {
    for (const auto &band : bands()) {
      band.validate();
      slopes_.push_back(detail::slopes(band.grid,band.density,band.interpolation));
    }
    for (const auto &p : poles())
      detail::require(std::isfinite(p.energy) && detail::finite(p.weight), "Nonfinite pole");
  }
  void single() const {
    detail::require(bands().empty() || (bands().size() == 1 && bands()[0].regular() && bands()[0].full()),
                    "No single regular density table; use bands");
  }

  double radius(double origin = 0) const {
    double r = 0;
    for (const auto &b : bands()) r = std::max({r,std::abs(b.window.first-origin),std::abs(b.window.second-origin)});
    for (const auto &p : poles()) if (p.weight != 0.) r = std::max(r,std::abs(p.energy-origin));
    return r;
  }

  friend double moment_distance(const Spectrum &, const Spectrum &, unsigned, double, double);
  Complex scaled_moment(unsigned n, double unit, double origin = 0) const {
    detail::Sum sum;
    for (const auto &p : poles())
      if (p.weight != 0.) sum += p.weight*std::pow((p.energy-origin)/unit,int(n));
    for (size_t i = 0; i < bands().size(); ++i) {
      const auto &b = bands()[i];
      if (b.regular() && b.full()) sum += detail::continuum_moment(b.grid,b.density,slopes_[i],n,unit,origin);
      else b.panels([&](size_t j, double l, double r) {
        sum += detail::band_moment(b,detail::piece(b,slopes_[i],j,l,r),n,unit,origin);
      });
    }
    return sum.value();
  }

  template<bool General = false, class Kernel>
  Complex thermal(const Kernel &kernel, std::vector<double> cuts, double atol, double bose_beta = 0.) const {
    detail::require(atol > 0 && std::isfinite(atol), "Invalid absolute tolerance");
    detail::WarningBatch warnings;
    detail::Sum sum;
    for (const auto &p : poles()) if (p.weight != 0.) sum += p.weight*kernel(p.energy);
    std::sort(cuts.begin(), cuts.end());
    for (size_t i = 0; i < bands().size(); ++i) {
      const auto &band = bands()[i];
      detail::check_spacing(band.grid,false);
      const double budget = atol/bands().size()/(band.grid.size()+cuts.size()+1);
      band.panels([&](size_t j, double l, double r) {
        if (band.density[j-1] == 0. && band.density[j] == 0.) return;
        const auto p = detail::piece(band,slopes_[i],j,l,r);
        const auto piece = [&](double a, double b) {
          auto sample = [&](double e) { return kernel(General ? detail::interior(e,a,b) : e); };
          if (!band.regular() && bose_beta && (a == 0 || b == 0)) {
            return detail::divided_integral(band,p.clip(a,b),a == 0,[&](double distance) -> Complex {
              const double sign = a == 0 ? 1. : -1.;
              if (bose_beta*distance < std::numeric_limits<double>::epsilon()) return -sign/bose_beta;
              return distance*kernel(sign*distance);
            },budget);
          }
          if (!band.regular()) return detail::band_integral(band,p.clip(a,b),[&](double u, double v) {
            return sample(u < v ? a+u : b-v);
          },budget);
          // Local coordinates retain the panel area even between adjacent doubles.
          const double width = b-a;
          auto integrand = [&](double u) {
            const double t = std::fma(u,width,a-l)/(r-l), v = std::fma(1-u,width,r-b)/(r-l);
            return (width*p.at(t,v))*sample(std::lerp(a,b,u));
          };
          if constexpr (General) return detail::kernel_integral(integrand,budget);
          else return detail::integrate(integrand,0.,1.,budget);
        };
        double a = l;
        for (double c : cuts) if (a < c && c < r) {
          sum += piece(a,c);
          a = c;
        }
        sum += piece(a,r);
      });
    }
    warnings.flush();
    return sum.value();
  }

public:
  explicit Spectrum(std::vector<double> x = {}, std::vector<Complex> density = {}, std::vector<Pole> poles = {},
                    Interpolation interpolation = Interpolation::linear)
      : Spectrum(Parts{{},std::move(poles)},interpolation) {
    if (!x.empty() || !density.empty()) {
      parts_.bands.emplace_back(std::move(x),std::move(density),0.,0.,interpolation);
      const auto &b = bands().front();
      slopes_.push_back(detail::slopes(b.grid,b.density,interpolation));
    }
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

  static Spectrum from_bands(std::vector<Band> bands, std::vector<Pole> poles = {}) {
    return Spectrum(Parts{std::move(bands),std::move(poles)},Interpolation::linear);
  }
  const std::vector<Band> &bands() const { return parts_.bands; }
  const std::vector<Pole> &poles() const { return parts_.poles; }
  const auto &grid() const {
    single();
    static const std::vector<double> empty;
    return bands().empty() ? empty : bands()[0].grid;
  }
  const auto &density() const {
    single();
    static const std::vector<Complex> empty;
    return bands().empty() ? empty : bands()[0].density;
  }
  Interpolation interpolation() const {
    detail::require(bands().size() <= 1,"Use individual band interpolation");
    return bands().empty() ? empty_method_ : bands()[0].interpolation;
  }
  std::vector<Interval> support() const { return parts_.support(true); }
  std::vector<Interval> continuum_support() const { return parts_.support(false); }
  std::vector<Interval> gaps() const { return detail::gaps_between(support()); }
  std::vector<Interval> continuum_gaps() const { return detail::gaps_between(continuum_support()); }
  std::vector<Pole> poles_in(double a, double b) const { return parts_.poles_in(a,b); }
  Spectrum restrict(double a, double b) const { return Spectrum(parts_.restrict(a,b),empty_method_); }
  Spectrum without_poles() const { return from_bands(bands()); }
  Spectrum only_poles() const { return from_poles(poles()); }
  Complex weight(double a, double b) const { return restrict(a,b).moment(0); }
  Complex continuum_weight(double a, double b) const { return restrict(a,b).without_poles().moment(0); }
  Complex pole_weight(double a, double b) const { return from_poles(poles_in(a,b)).moment(0); }
  Spectrum shifted(double offset) const { return Spectrum(parts_.shifted(offset,false),empty_method_); }
  Spectrum reflected() const { return Spectrum(parts_.shifted(0,true),empty_method_); }
  Spectrum merge_poles(double tolerance = 0.) const { return Spectrum(parts_.merged(tolerance),empty_method_); }
  Spectrum compress_poles(double tolerance) const {
    detail::require(tolerance >= 0 && std::isfinite(tolerance),"Invalid pole tolerance");
    for (auto p : poles())
      detail::require(p.weight.imag() == 0 && p.weight.real() >= 0,"Compression requires positive residues");
    const auto sorted = parts_.merged(0.).poles;
    std::vector<Pole> out;
    for (size_t i = 0; i < sorted.size();) {
      const double e = sorted[i].energy;
      size_t j = i;
      detail::Sum mass, first;
      do {
        const auto &p = sorted[j++];
        mass += p.weight;
        first += (p.energy-e)*p.weight;
      } while (j < sorted.size() && sorted[j].energy-e <= tolerance);
      out.push_back({e+first.value().real()/mass.value().real(),mass.value()});
      i = j;
    }
    return from_bands(bands(),std::move(out));
  }
  Spectrum operator+(const Spectrum &other) const {
    auto out = parts_;
    out.bands.insert(out.bands.end(),other.bands().begin(),other.bands().end());
    out.poles.insert(out.poles.end(),other.poles().begin(),other.poles().end());
    return Spectrum(std::move(out),empty_method_);
  }
  Spectrum operator*(Complex factor) const {
    detail::require(detail::finite(factor),"Invalid scale");
    // Steffen limiting acts separately on Re and Im. Mixing the two
    // before recomputing the derivatives would change the interpolant.
    if (factor.real() != 0 && factor.imag() != 0 && std::any_of(bands().begin(),bands().end(),
        [](const Band &b) { return b.interpolation == Interpolation::steffen; })) {
      auto s = without_poles();
      return s*factor.real()+s*Complex(0,factor.imag())+only_poles()*factor;
    }
    auto out = parts_;
    for (auto &b : out.bands) for (auto &y : b.density) y *= factor;
    for (auto &p : out.poles) p.weight *= factor;
    return Spectrum(std::move(out),empty_method_);
  }
  friend Spectrum operator*(Complex factor, const Spectrum &s) { return s*factor; }

  Complex continuum(double e) const {
    detail::require(std::isfinite(e), "Nonfinite interpolation argument");
    detail::Sum result, ends;
    bool start = false, finish = false;
    for (size_t i = 0; i < bands().size(); ++i) {
      const auto &b = bands()[i];
      if (e < b.window.first || e > b.window.second) continue;
      const auto &x = b.grid;
      const size_t j = std::lower_bound(x.begin(),x.end(),e)-x.begin();
      Complex y = b.density[j];
      if (x[j] != e) {
        detail::check_zero_panel(x[j-1],x[j]);
        const double h = x[j]-x[j-1];
        y = detail::piece(b,slopes_[i],j,x[j-1],x[j]).at((e-x[j-1])/h,(x[j]-e)/h);
      }
      if (e == b.window.first || e == b.window.second) {
        start |= e == b.window.first;
        finish |= e == b.window.second;
        if (y != 0.) ends += y*detail::edge_factor(b,e);
      } else if (y != 0.) result += y*detail::edge_factor(b,e);
    }
    // At a shared boundary use the mean of the two one-sided limits.
    result += (start && finish ? .5 : 1.)*ends.value();
    return result.value();
  }

  // Change only the numerator. In particular retain the original knot
  // spacings and z-E even when the origin is far from a cluster of knots.
  Complex weighted_about(Complex z, unsigned order, double origin) const {
    detail::require(detail::finite(z) && std::isfinite(origin), "Nonfinite frequency or energy origin");
    detail::require(order <= 2, "Energy weighting supports powers 0, 1 and 2");
    if (order == 1 && std::abs(z-origin)/2 > radius(origin))
      return detail::checked((moment_about(1,origin)+weighted_about(z,2,origin))/(z-origin));
    if (z.imag() == 0) z.imag(0.);
    if (!order) if (auto e = detail::nearby_node(bands(),poles(),z))
      return detail::checked((*this)(*e)+(z-*e)*detail::deflated(bands(),poles(),*e,z));
    detail::Sum sum, jump;
    double factored_start = 0., factored_end = 0.;
    double distance = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < bands().size(); ++i) {
      const auto &b = bands()[i];
      if (bands().size() == 1 && b.regular() && b.full()) {
        sum += detail::transform(b.grid,b.density,slopes_[i],z,order,origin);
        continue;
      }
      b.panels([&](size_t j, double l, double r) {
        if (b.density[j-1] == 0. && b.density[j] == 0.) return;
        distance = std::min(distance,std::max({0.,l-z.real(),z.real()-r}));
        const auto p = detail::piece(b,slopes_[i],j,l,r);
        if (!order || z != origin) {
          if (z == l && p.l != 0.) {
            const auto v = p.l*detail::edge_factor(b,l);
            jump += v;
            if (!b.regular() && l == b.window.first) factored_start += std::abs(v);
          }
          if (z == r && p.r != 0.) {
            const auto v = p.r*detail::edge_factor(b,r);
            jump += -v;
            if (!b.regular() && r == b.window.second) factored_end += std::abs(v);
          }
        }
        detail::add_band_transform(sum,b,p,z,order,origin);
      });
    }
    // Adjacent inverse bands can use different powers or log scales.
    // Their physical endpoint densities then agree only up to rounding.
    if (std::abs(jump.value()) > 32*std::numeric_limits<double>::epsilon()*std::min(factored_start,factored_end))
      throw std::domain_error("Logarithmic divergence at a spectral jump");
    for (auto [e,w] : poles()) {
      if (w == 0.0 || (e == origin && order > 0)) continue;
      if (z == e) throw std::domain_error("Evaluation at a discrete pole");
      distance = std::min(distance,std::abs(e-z.real()));
      for (unsigned k = 0; k < order; ++k) w *= e-origin;
      sum += w/(z-e);
    }
    if (bands().size() == 1 && bands()[0].regular() && bands()[0].full())
      detail::check_gap(grid(),density(),z,distance);
    else detail::check_gap({},{},z,distance);
    return sum.value();
  }

  Complex weighted(Complex z, unsigned order) const { return weighted_about(z,order,0.); }
  Complex operator()(Complex z) const { return weighted(z,0); }
  Complex broadened(double energy, double width) const {
    detail::require(width > 0 && std::isfinite(width),"Expected positive Lorentzian half width");
    const Complex z(energy,width);
    return detail::checked(((*this)(std::conj(z))-(*this)(z))/Complex(0.,2*pi));
  }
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

  template<class Kernel>
  Complex integrate(const Kernel &kernel, std::vector<double> cuts = {}, double atol = 1e-11) const {
    detail::unique_grid(cuts);
    return thermal<true>([&](double e) { return detail::checked(kernel(e)); },std::move(cuts),atol);
  }

  template<class Kernel>
  Spectrum reweight(const Kernel &kernel, std::vector<double> cuts = {}, double atol = 1e-8,
                    double rtol = 1e-5, size_t max_points = 100000) const {
    const detail::Accuracy tol(atol,rtol,max_points);
    detail::unique_grid(cuts);
    std::vector<Pole> lines;
    for (auto p : poles()) if (p.weight != 0.) {
      p.weight *= kernel(p.energy);
      if (p.weight != 0.) lines.push_back(p);
    }
    std::vector<Band> result;
    for (size_t i = 0; i < bands().size(); ++i) {
      const auto &b = bands()[i];
      auto [x,y] = detail::tabulate(detail::band_seeds(b,cuts,true),[&](double e) {
        const auto v = detail::prefactor(b,slopes_[i],e);
        return v == 0. ? v : detail::checked(v*Complex(kernel(e)));
      },tol);
      result.push_back(detail::replace_table(b,std::move(x),std::move(y)));
    }
    return from_bands(std::move(result),std::move(lines));
  }

  std::pair<Spectrum,Spectrum> thermal_split(double temperature, double atol = 1e-8,
                                             double rtol = 1e-5, size_t max_points = 100000) const {
    detail::require(temperature >= 0 && std::isfinite(temperature),"Invalid temperature");
    const detail::Accuracy tol(atol,rtol,max_points);
    if (temperature == 0) {
      const double inf = std::numeric_limits<double>::infinity();
      auto a = without_poles().restrict(-inf,0), b = without_poles().restrict(0,inf);
      for (auto p : poles()) {
        if (p.energy == 0) p.weight *= .5;
        if (p.energy <= 0) a.parts_.poles.push_back(p);
        if (p.energy >= 0) b.parts_.poles.push_back(p);
      }
      return {std::move(a),std::move(b)};
    }
    auto part = [&](double sign) {
      const double w = std::min(temperature,std::numeric_limits<double>::max()/64)*32;
      return reweight([=](double e) { return fermi(sign*e,temperature); },{-w,0,w},tol.atol,tol.rtol,tol.limit);
    };
    return {part(1.),part(-1.)};
  }

  Spectrum refine(double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) const {
    return reweight([](double) { return 1.; },{},atol,rtol,max_points);
  }
  Spectrum regrid(std::span<const double> grid) const {
    detail::check_grid(grid);
    std::vector<Band> result;
    for (size_t i = 0; i < bands().size(); ++i) {
      const auto &b = bands()[i];
      detail::require(grid.front() <= b.window.first && grid.back() >= b.window.second,
                      "Mesh must cover all active bands");
      auto x = detail::band_seeds(b,grid,false);
      std::vector<Complex> y;
      for (double e : x) y.push_back(detail::prefactor(b,slopes_[i],e));
      for (size_t j = 1; j < x.size(); ++j) if (y[j-1] == 0. && y[j] == 0.) {
        auto it = std::upper_bound(b.grid.begin(),b.grid.end(),x[j-1]);
        for (; it != b.grid.end() && *it < x[j]; ++it)
          detail::require(b.density[it-b.grid.begin()] == 0.,"Mesh misses an entire band");
      }
      result.push_back(detail::replace_table(b,std::move(x),std::move(y)));
    }
    return from_bands(std::move(result),poles());
  }
  Spectrum simplify(double atol = 1e-8, double rtol = 1e-5) const {
    const detail::Accuracy tol(atol,rtol,100000);
    std::vector<Band> result;
    for (const auto &b : bands()) {
      if (b.interpolation == Interpolation::linear) result.push_back(detail::simplify_band(b,tol));
      else {
        const auto linear = from_bands({b}).refine(atol/2,rtol/2);
        result.push_back(detail::simplify_band(linear.bands()[0],{atol/2,rtol/2,tol.limit}));
      }
    }
    return from_bands(std::move(result),poles());
  }

  // Finite geometric series for a known compact measure. Bound the total
  // variation componentwise since Steffen acts separately on Re and Im.
  TailEstimate tail(Complex z, unsigned terms) const {
    const double r = radius(), magnitude = std::abs(z);
    detail::require(terms > 0 && terms <= 33, "Expected 1 to 33 tail terms");
    detail::require(std::isfinite(magnitude) && magnitude > r, "Tail requires |z| outside the spectral support");
    if (r == 0) return {(*this)(z),0.};
    detail::Sum mass;
    for (const auto &p : poles()) mass += std::abs(p.weight);
    for (const auto &band : bands()) band.panels([&](size_t j, double l, double u) {
      const auto a = band.density[j-1], b = band.density[j];
      const double scale = std::hypot(std::max(std::abs(a.real()),std::abs(b.real())),
                                      std::max(std::abs(a.imag()),std::abs(b.imag())));
      if (band.regular()) mass += (u-l)*scale;
      else mass += detail::band_integral(band,{l,u,scale,scale,{}},[](double,double) { return 1.; });
    });
    Complex result = 0;
    for (unsigned k = terms; k > 0; --k) result = scaled_moment(k-1,r)+(r/z)*result;
    const double bound = mass.value().real()/(magnitude-r)*std::pow(r/magnitude,int(terms));
    return {detail::checked(result/z),detail::checked(bound).real()};
  }

  Complex occupation(double temperature, double atol = 1e-11) const {
    detail::require(temperature >= 0 && std::isfinite(temperature), "Invalid temperature");
    if (temperature == 0) {
      detail::require(atol > 0 && std::isfinite(atol), "Invalid absolute tolerance");
      detail::WarningBatch warnings;
      detail::Sum sum;
      for (const auto &p : poles()) sum += p.weight*fermi(p.energy,0.);
      for (size_t i = 0; i < bands().size(); ++i) {
        const auto &band = bands()[i];
        detail::check_spacing(band.grid,false);
        band.panels([&](size_t j, double a, double b) {
          if (a < 0) sum += detail::band_moment(band,detail::piece(band,slopes_[i],j,a,std::min(b,0.)),0,1.,0.);
        });
      }
      warnings.flush();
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
    for (const auto &band : bands()) if (band.window.first <= 0 && band.window.second >= 0) {
      const auto it = std::lower_bound(band.grid.begin(),band.grid.end(),0.);
      const bool onset = (band.grid.front() == 0. && band.onset(true) > 0.) ||
                         (band.grid.back() == 0. && band.onset(false) > 0.);
      detail::require(onset || (it != band.grid.end() && *it == 0. && band.density[it-band.grid.begin()] == 0.),
                      "Bosonic continuum needs an explicit zero-density knot at zero");
    }
    const auto kernel = [=](double e) { return detail::tau_kernel(e,tau,beta,Statistics::boson); };
    return detail::checked(thermal(kernel,detail::tau_cuts(tau,beta),atol,beta)-static_weight);
  }
  std::vector<Complex> boson_time(std::span<const double> tau, double beta, Complex static_weight = 0.,
                                  double atol = 1e-11) const {
    return detail::sample(tau,[&](double t) { return boson_time(t,beta,static_weight,atol); });
  }
};

} // namespace zeleno
