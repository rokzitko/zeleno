// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "hilbert.hpp"
#include <concepts>
#include <optional>
#include <utility>

namespace zeleno {

using Interval = std::pair<double,double>;

namespace detail {
inline void check_interval(double a, double b) {
  require(a < b && !std::isnan(a) && !std::isnan(b), "Expected increasing interval bounds");
}

// Keep the original knots when restricting a band. Recomputing Steffen
// derivatives or moving the power-law origins would change its density.
template<class Value>
struct BandData {
  std::vector<double> grid;
  std::vector<Value> density;
  double left_power, right_power;
  Interpolation interpolation;
  Interval window;
  int left_log, right_log;

  BandData(std::vector<double> x, std::vector<Value> y, double p, double q, Interpolation method,
           std::optional<Interval> range, int m, int n)
      : grid(std::move(x)), density(std::move(y)), left_power(p), right_power(q), interpolation(method),
        left_log(m), right_log(n) {
    check_grid(grid);
    window = range.value_or(Interval{grid.front(),grid.back()});
    validate();
  }
  void validate() const {
    check_grid(grid);
    require(density.size() == grid.size(), "Mesh and prefactor lengths differ");
    if (marginal()) {
      require((left_power == -1 && left_log == -2 && !right_power && !right_log) ||
              (right_power == -1 && right_log == -2 && !left_power && !left_log),
              "Inverse logarithm requires one marginal edge with power -1 and log order -2");
    } else {
      require(left_power > -1 && right_power > -1 && std::isfinite(left_power) && std::isfinite(right_power),
              "Band edge powers must be finite and greater than -1");
      require(left_log <= 2 && right_log <= 2, "Band logarithm orders must be 0, 1 or 2");
    }
    require(grid.front() <= window.first && window.first < window.second && window.second <= grid.back(),
            "Invalid band window");
    require(interpolation == Interpolation::linear ||
            (interpolation == Interpolation::steffen && grid.size() >= 3), "Invalid band interpolation");
    for (const auto &v : density) {
      if constexpr (std::is_same_v<Value,Complex>) require(finite(v),"Nonfinite band prefactor");
      else require(interpolation == Interpolation::linear && v.rows() > 0 && v.rows() == v.cols() &&
                   v.rows() == density.front().rows() && v.allFinite(), "Invalid matrix band");
    }
  }
  bool regular() const { return left_power == 0 && right_power == 0 && !left_log && !right_log; }
  bool marginal() const { return left_log < 0 || right_log < 0; }
  // log(W/d) has a simple zero at the opposite end of the original band.
  double onset(bool left) const { return left ? left_power+std::max(0,right_log) : right_power+std::max(0,left_log); }
  bool divergent(bool left) const {
    return onset(left) < 0 || (onset(left) == 0 && (left ? left_log : right_log));
  }
  bool full() const { return window.first == grid.front() && window.second == grid.back(); }
  template<class F>
  void panels(F visit) const {
    for (size_t j = 1; j < grid.size(); ++j) {
      const double a = std::max(grid[j-1],window.first), b = std::min(grid[j],window.second);
      if (a < b) visit(j,a,b);
    }
  }
};

inline bool zero(Complex x) { return x == 0.; }
template<class M> bool zero(const M &x) { return x.isZero(0.); }

inline std::vector<Interval> merge_support(std::vector<Interval> ranges) {
  std::sort(ranges.begin(),ranges.end());
  std::vector<Interval> result;
  for (auto [a,b] : ranges) {
    if (result.empty() || a > result.back().second) result.emplace_back(a,b);
    else result.back().second = std::max(b,result.back().second);
  }
  return result;
}

inline std::vector<Interval> gaps_between(const std::vector<Interval> &ranges) {
  std::vector<Interval> result;
  for (size_t j = 1; j < ranges.size(); ++j) result.emplace_back(ranges[j-1].second,ranges[j].first);
  return result;
}

template<class B, class P>
struct Parts {
  std::vector<B> bands;
  std::vector<P> poles;

  std::vector<Interval> support(bool include_poles) const {
    std::vector<Interval> ranges;
    for (const auto &band : bands) band.panels([&](size_t j, double a, double b) {
      if (!zero(band.density[j-1]) || !zero(band.density[j])) ranges.emplace_back(a,b);
    });
    if (include_poles)
      for (const auto &p : poles) if (!zero(p.weight)) ranges.emplace_back(p.energy,p.energy);
    return merge_support(std::move(ranges));
  }
  std::vector<P> poles_in(double a, double b) const {
    check_interval(a,b);
    std::vector<P> result;
    for (const auto &p : poles) if (a <= p.energy && p.energy < b) result.push_back(p);
    return result;
  }
  Parts restrict(double a, double b) const {
    Parts out{{},poles_in(a,b)};
    for (const auto &band : bands) {
      const double l = std::max(a,band.window.first), r = std::min(b,band.window.second);
      if (l < r) {
        out.bands.push_back(band);
        out.bands.back().window = {l,r};
      }
    }
    return out;
  }
  Parts shifted(double offset, bool reflect) const {
    require(std::isfinite(offset),"Invalid spectral shift");
    Parts result = *this;
    for (auto &band : result.bands) {
      auto &[l,r] = band.window;
      if (reflect) {
        std::reverse(band.grid.begin(),band.grid.end());
        std::reverse(band.density.begin(),band.density.end());
        std::swap(band.left_power,band.right_power);
        std::swap(band.left_log,band.right_log);
        std::swap(l,r);
      }
      for (auto &e : band.grid) e = reflect ? -e : e+offset;
      l = reflect ? -l : l+offset;
      r = reflect ? -r : r+offset;
    }
    for (auto &p : result.poles) p.energy = reflect ? -p.energy : p.energy+offset;
    return result;
  }
  Parts merged(double tolerance) const {
    require(std::isfinite(tolerance) && tolerance >= 0,"Invalid pole tolerance");
    auto sorted = poles;
    std::stable_sort(sorted.begin(),sorted.end(),[](const P &a, const P &b) { return a.energy < b.energy; });
    Parts out{bands,{}};
    for (size_t i = 0; i < sorted.size();) {
      size_t j = i+1;
      while (j < sorted.size() && sorted[j].energy-sorted[i].energy <= tolerance) ++j;
      auto p = sorted[i];
      auto sum = [&](auto entry) {
        Sum s;
        for (size_t k = i; k < j; ++k) s += entry(sorted[k].weight);
        return s.value();
      };
      if constexpr (std::is_same_v<decltype(p.weight),Complex>) p.weight = sum([](Complex v) { return v; });
      else for (auto k = 0; k < p.weight.size(); ++k) p.weight(k) = sum([&](const auto &m) { return m(k); });
      if (!zero(p.weight)) out.poles.push_back(std::move(p));
      i = j;
    }
    return out;
  }
};
} // namespace detail

struct Band : detail::BandData<Complex> {
  Band(std::vector<double> energy, std::vector<Complex> density, double left_power = 0., double right_power = 0.,
       Interpolation interpolation = Interpolation::linear, std::optional<Interval> window = {},
       int left_log = 0, int right_log = 0)
      : BandData(std::move(energy),std::move(density),left_power,right_power,interpolation,window,left_log,right_log) {}
  template<std::same_as<double> T>
  Band(std::vector<double> energy, const std::vector<T> &density, double left_power = 0., double right_power = 0.,
       Interpolation interpolation = Interpolation::linear, std::optional<Interval> window = {},
       int left_log = 0, int right_log = 0)
      : Band(std::move(energy),std::vector<Complex>(density.begin(),density.end()),left_power,right_power,
             interpolation,window,left_log,right_log) {}
};

namespace detail {
struct Piece {
  double a, b;
  Complex l, r;
  Shape s;

  Complex at(double t, double v) const { return interpolate(l,r,s,t,v); }
  Piece clip(double lo, double hi) const {
    if (lo == a && hi == b) return *this;
    const double t = (lo-a)/(b-a), u = (hi-a)/(b-a), width = (hi-lo)/(b-a);
    // Restrict the original cubic, retaining its second and third derivatives.
    const auto curvature = s.r-2.*s.l, cubic = s.l-s.r;
    return {lo,hi,at(t,(b-lo)/(b-a)),at(u,(b-hi)/(b-a)),
            {-width*width*(curvature+(2*t+u)*cubic),-width*width*(curvature+(t+2*u)*cubic)}};
  }
};

inline Piece piece(const Band &band, std::span<const Complex> d, size_t j, double a, double b) {
  const auto &x = band.grid;
  const auto &y = band.density;
  return Piece{x[j-1],x[j],y[j-1],y[j],shape(d,j,x[j]-x[j-1],y[j]-y[j-1])}.clip(a,b);
}

inline double edge_log(double d, double other) {
  // Using log(W)-log(d) would lose the entire onset at the far edge.
  return d < other*std::numeric_limits<double>::epsilon() ? std::log(other)-std::log(d)
                                                        : std::log1p(other/d);
}

inline double edge_factor(const Band &band, double e) {
  const double a = e-band.grid.front(), b = band.grid.back()-e;
  if (a == 0 || b == 0) {
    if (band.divergent(a == 0)) throw std::domain_error("Divergent band edge");
    if (band.onset(a == 0) > 0) return 0.;
  }
  if (band.marginal()) {
    const double d = band.left_log < 0 ? a : b;
    const double t = 1+edge_log(d,band.left_log < 0 ? b : a);
    return 1/(d*t*t)/(std::min(band.left_log,band.right_log) == -3 ? t : 1.);
  }
  const auto side = [](double d, double other, double power, unsigned opposite_log) {
    if (!opposite_log) return std::pow(d,power);
    // At a soft onset the logarithm is d/other to machine precision.
    // Combine powers before either factor can overflow or underflow.
    if (d < other*std::numeric_limits<double>::epsilon())
      return std::pow(d,1+power)/other*(opposite_log == 2 ? d/other : 1.);
    return std::pow(d,power)*std::pow(edge_log(other,d),int(opposite_log));
  };
  return side(a,b,band.left_power,band.right_log)*side(b,a,band.right_power,band.left_log);
}

// Double-exponential quadrature on a panel, accumulated from each end.
// The two distances are kept separately, even when E rounds to an edge.
// Include the Jacobian in the exponent before forming a divergent weight.
template<class B, class F>
Complex edge_integral(const B &band, double a, double b, F f, double atol = 0.,
                      double left_divisor = 0., double right_divisor = 0., double distance = 1.,
                      double log_scale = 0., double target_step = .125,
                      std::vector<std::pair<double,double>> *nodes = nullptr) {
  const double h = b-a, p = band.left_power, q = band.right_power;
  const double l = a-band.grid.front(), r = band.grid.back()-b;
  const double logh = std::log(h);
  const int inverse_order = -std::min({0,band.left_log,band.right_log});
  const bool marginal = inverse_order != 0;
  const bool singular = marginal && (band.left_log < 0 ? l == 0 : r == 0);
  const double width = band.grid.back()-band.grid.front();
  const double umax = singular ? 1/(1+std::log(width)-logh) : 0.;
  if (marginal) require(!left_divisor && !right_divisor,"Unsupported additional marginal edge divisor");
  Complex prev = 0;
  for (double step = .5; step >= 1./4096; step *= .5) {
    if (nodes) nodes->clear();
    Sum sum;
    double amplitude = 0;
    // Sum reflected halves in their own local order. A symmetric pair
    // must cancel exactly at zero, including at a Dyson crossing.
    for (bool right : {false,true}) {
      Sum half;
      // Include a possible 1/distance kernel before truncating the tail.
      // At a soft edge fold 1/(E-a) directly into the Jacobian.
      const double rate = singular ? 1. : right ? (1-right_divisor)+(r == 0 ? band.onset(false) : 0.)
                                : (1-left_divisor)+(l == 0 ? band.onset(true) : 0.);
      double extra = distance > 0 ? std::max(0.,logh-std::log(distance)) : 0.;
      // Clipping just inside a divergent edge leaves a finite but large
      // endpoint factor. Resolve that layer even for a constant kernel.
      const double offset = right ? r : l, power = right ? q : p;
      if (power < 0 && offset > 0 && offset < h)
        extra -= power*(logh-std::log(offset));
      const double limit = std::asinh((48+extra)/(pi*std::min(1.,rate)));
      for (int i = 0; i*step <= limit; ++i) {
        const double s = i*step, arg = -pi*std::sinh(s), t = std::exp(arg);
        const double v = 1/(1+t), u = t*v;
        // After a change of units h*t can be normal even when t is zero.
        const double small = arg < -700 ? std::exp(logh+arg) : h*u;
        const double dl = right ? h*v : small, dr = right ? small : h*v;
        const double lv = logh-std::log1p(t);
        const double ll = l == 0 ? lv : std::log(l+dl);
        const double lr = r == 0 ? lv : std::log(r+dr);
        const double jac = (i ? step : step/2)*pi*std::cosh(s)*v*v;
        if (singular) {
          // du = dd/[d(1+log(W/d))^2]. Keep u even when d underflows;
          // the omitted mass would otherwise decay only as 1/log(d).
          const double log_ratio = -(right ? t : 1/t)/umax;
          const double d = h*std::exp(log_ratio), other = -h*std::expm1(log_ratio);
          const double dl = band.left_log < 0 ? d : other, dr = band.left_log < 0 ? other : d;
          const double y = (right ? v : u)*umax;
          // Differentiating the weight by parts introduces one extra
          // inverse logarithm, i.e. a factor y in the transformed measure.
          const double w = jac*t*umax*std::exp(log_scale);
          const auto value = f(dl,dr,inverse_order == 3 ? w*y : w,d && y ? w*d/(y*y) : 0.);
          if (nodes && value != 0.) nodes->emplace_back(dl < dr ? a+dl : b-dr,value.real());
          amplitude += std::abs(value);
          half += value;
          continue;
        }
        double exponent = logh+log_scale+rate*arg+((p-left_divisor)*ll+(q-right_divisor)*lr);
        if (marginal) {
          const double d = band.left_log < 0 ? l+dl : r+dr;
          exponent -= inverse_order*std::log1p(std::log(width)-std::log(d));
        } else if (band.left_log || band.right_log) {
          // Return log(log(W/d)). At the soft end its factor exp(arg)
          // is already in rate; at the divergent end d can underflow.
          const auto log_weight = [&](bool left, double d, double other, double ld, double lo) {
            if (left == right && (left ? r : l) == 0.) {
              const double t = other/d;
              return lo-ld+(t == 0 ? 0. : std::log(std::log1p(t)/t));
            }
            if (left != right && (left ? l : r) == 0. && arg < -36)
              return std::log(lo-ld-arg);
            if (other < d*std::numeric_limits<double>::epsilon()) return lo-ld;
            return std::log(edge_log(d,other));
          };
          if (band.left_log) exponent += band.left_log*log_weight(true,l+dl,r+dr,ll,lr);
          if (band.right_log) exponent += band.right_log*log_weight(false,r+dr,l+dl,lr,ll);
        }
        const double weight = jac*std::exp(exponent);
        const Complex value = f(dl,dr,weight,arg < -700 ? jac*small : jac*h*t);
        if (nodes && value != 0.) nodes->emplace_back(dl < dr ? a+dl : b-dr,value.real());
        amplitude += std::abs(value);
        half += value;
      }
      sum += half.value();
    }
    const auto result = sum.value();
    if (step <= target_step && std::abs(result-prev) <= atol+3e-14*amplitude) return result;
    prev = result;
  }
  throw std::runtime_error("Band quadrature did not converge; refine the prefactor mesh");
}

template<class B, class F>
Complex band_integral(const B &band, const Piece &p, F kernel, double atol = 0.) {
  return edge_integral(band,p.a,p.b,[&](double l, double r, double weight, double) {
    return weight*p.at(l/(p.b-p.a),r/(p.b-p.a))*kernel(l,r);
  },atol);
}

// Integrate A(E)/|E-edge| times a smooth factor. Remove the zero from
// the polynomial if possible; otherwise lower the endpoint power by one.
// The distance itself can underflow for exponents close to -1.
template<class F>
Complex divided_integral(const Band &band, const Piece &p, bool left, F kernel, double atol = 0.) {
  const bool polynomial = (left ? p.l : p.r) == 0.;
  const double h = p.b-p.a;
  return edge_integral(band,p.a,p.b,[&](double l, double r, double weight, double) {
    const double t = l/h, v = r/h;
    Complex y;
    if (!polynomial) y = p.at(t,v);
    else {
      const auto correction = v*p.s.l+t*p.s.r;
      y = (left ? p.r+v*correction : p.l+t*correction)/h;
    }
    return weight*y*kernel(left ? l : r);
  },atol,!polynomial && left,!polynomial && !left);
}

template<class B>
Complex band_moment(const B &band, const Piece &p, unsigned n, double unit, double origin) {
  if (!band.regular()) return band_integral(band,p,[&](double l, double r) {
    return std::pow((l < r ? (p.a-origin)+l : (p.b-origin)-r)/unit,int(n));
  });
  Sum result;
  const double scale = (p.b-p.a)/double((n+1)*(n+2));
  for (unsigned k = 0; k <= n; ++k) {
    const double l = n+1-k, r = k+1;
    const Complex term = l*p.l+r*p.r+(l*r/((n+3)*(n+4)))*((l+1)*p.s.l+(r+1)*p.s.r);
    result += scale*(std::pow((p.a-origin)/unit,int(n-k))*std::pow((p.b-origin)/unit,int(k)))*term;
  }
  return result.value();
}

// Coefficients in t in [0,1] oriented away from the selected edge.
inline auto edge_polynomial(const Piece &p, bool left, unsigned order, double origin) {
  const double edge = left ? p.a : p.b, width = left ? p.b-p.a : p.a-p.b;
  const auto l = left ? p.l : p.r, r = left ? p.r : p.l;
  const auto a = left ? p.s.l : p.s.r, b = left ? p.s.r : p.s.l;
  std::array<Complex,6> c{l,r-l+a,b-2.*a,a-b};
  unsigned degree = a == 0. && b == 0. ? 1 : 3;
  for (unsigned n = 0; n < order; ++n) {
    for (unsigned j = ++degree; j > 0; --j) c[j] = (edge-origin)*c[j]+width*c[j-1];
    c[0] *= edge-origin;
  }
  return std::pair{c,degree};
}

// Integral of the weighted polynomial divided by sqrt(distance to edge).
// For |q| < 1/4 obtain J0 by subtracting the tail [1,infinity) from the
// half-line integral; then J_k = q J_{k-1} - 1/(k-1/2).
inline Complex root_panel(const Piece &p, bool left, Complex z, unsigned order, double origin) {
  const double edge = left ? p.a : p.b, width = left ? p.b-p.a : p.a-p.b;
  const Complex q = (z-edge)/width;
  const auto [c,degree] = edge_polynomial(p,left,order,origin);
  Sum sum;
  // Re q >= 0. Taking sqrt(-q) via polar coordinates on the cut can
  // leak cos(pi/2)/sqrt(q) into the principal value on some platforms.
  sum += Complex(0.,-std::copysign(pi,q.imag()))/std::sqrt(q);
  Complex power = 1.;
  for (int k = 0; k < 32; ++k) {
    sum += power/(k+.5);
    power *= q;
  }
  Complex j = sum.value();
  Sum result;
  result += c[0]*j;
  for (unsigned k = 1; k <= degree; ++k) {
    j = q*j-1./(k-.5);
    result += c[k]*j;
  }
  return result.value()/std::copysign(std::sqrt(std::abs(width)),width);
}

// For a pure logarithmic edge the constant integral on the unit panel is
// m! Li_{m+1}(1/q), q=(z-edge)/signed_width. Invert the argument for
// |q|<1/4, including the shift c=log(band_width/panel_width). Accumulate
// radial and angular terms separately across panels: the large radial
// terms cancel at a symmetric saddle, leaving a finite real step.
inline void log_panel(Sum &sum, const Band &band, const Piece &p, bool left, Complex z,
                      unsigned order, double origin) {
  const double edge = left ? p.a : p.b, sign = left ? 1. : -1., h = p.b-p.a;
  const double width = band.grid.back()-band.grid.front();
  const bool squared = (left ? band.left_log : band.right_log) == 2;
  const auto [coeff,degree] = edge_polynomial(p,left,order,origin);
  const Complex u = sign*(z-edge), q = u/h;
  const double c = edge_log(h,left ? band.grid.back()-p.b : p.a-band.grid.front());
  Complex y = coeff[degree];
  for (unsigned k = degree; k > 0; --k) {
    const double m = squared ? c*c+2*c/k+2./(k*k) : c+1./k;
    sum += (-sign*m/k)*y;
    y = q*y+coeff[k-1];
  }
  y *= sign;
  const double radius = std::abs(u);
  const double log_radius = std::fpclassify(radius) == FP_SUBNORMAL
                          ? std::log(std::abs(u*0x1p128))-std::log(0x1p128) : std::log(radius);
  const double l = log_radius-std::log(width), theta = std::arg(-u);
  if (squared) {
    sum += y*(l*l*l/3);
    sum += y*Complex(l*(pi*pi/3-theta*theta),theta*(l*l+(pi*pi-theta*theta)/3));
    sum += y*(c*c*c/3);
  } else {
    sum += y*(-l*l/2);
    sum += y*Complex(theta*theta/2-pi*pi/6,-l*theta);
    sum += y*(c*c/2);
  }
  Complex power = q;
  for (int k = 1; k <= 32; ++k) {
    const double m = squared ? c*c-2*c/k+2./(k*k) : c-1./k;
    sum += (m/k)*power*y;
    power *= q;
  }
}

// Difference of log(phi(y)) and log(phi(x)), phi(x)=-log(1-x)/x.
// Near a soft edge combine the zero of the opposite logarithm with
// the power first. For p close to -1 their variations nearly cancel.
inline double log_onset_change(double x, double y, double delta) {
  double slope = .5, term = 1., power = 1.;
  for (int k = 3; k <= 32; ++k) {
    power *= x;
    term = y*term+power;
    slope += term/k;
    if (term < 1e-17) break;
  }
  return std::log1p(delta*slope*(x == 0 ? 1. : x/(-std::log1p(-x))));
}

inline Complex band_transform(const Band &band, const Piece &p, Complex z, unsigned order, double origin,
                              double log_scale = 0.) {
  if (band.regular()) return panel(p.a,p.b,p.l,p.r,p.s,z,order,origin);
  const double w = z.real(), a = band.grid.front(), b = band.grid.back();
  if (order && z == origin) return -band_moment(band,p,order-1,1.,origin);
  // At a one-sided soft edge the inverse moment of each monomial
  // is elementary. A quadrature residual here can move a threshold pole.
  if (!band.left_log && !band.right_log &&
      ((z == a && p.a == a && !band.right_power && band.left_power > 0) ||
       (z == b && p.b == b && !band.left_power && band.right_power > 0))) {
    const double power = z == a ? band.left_power : band.right_power;
    const auto [v,n] = edge_polynomial(p,z == a,order,origin);
    Sum sum;
    for (unsigned j = 0; j <= n; ++j) sum += v[j]/(power+j);
    return (z == a ? -1. : 1.)*std::pow(p.b-p.a,power)*sum.value();
  }
  if (z == a && p.a == a && (band.onset(true) > 0 || p.l == 0.))
    return -divided_integral(band,p,true,[&](double l) { return std::pow((a-origin)+l,int(order)); });
  if (z == b && p.b == b && (band.onset(false) > 0 || p.r == 0.))
    return divided_integral(band,p,false,[&](double r) { return std::pow((b-origin)-r,int(order)); });
  const double h = p.b-p.a;
  const bool in = w >= p.a && w <= p.b;
  const bool logs = band.left_log || band.right_log;
  // An inverse square root has a divergent imaginary part but a finite
  // principal value. Integrate that factor exactly, subtracting only
  // the smooth opposite-edge factor in the quadrature below.
  const bool left = !logs && in && p.a == a && band.left_power == -.5 && std::abs(z.imag()) < w-a && std::abs(z-a) < h/4;
  const bool right = !logs && in && p.b == b && band.right_power == -.5 && std::abs(z.imag()) < b-w && std::abs(z-b) < h/4;
  const double lp = left ? 0. : band.left_power, rp = right ? 0. : band.right_power;
  // Subtract the edge factor at the real projection only locally. Near a
  // coherence peak this factor can dwarf the integral on the rest of the
  // panel, especially if Im z exceeds the distance to the threshold.
  double radius = h;
  // The shifted inverse logarithm is smooth at the opposite endpoint.
  // There the polynomial subtraction must include the finite jump.
  if (lp || (logs && !band.marginal())) radius = std::min(radius,w-a);
  if (rp || (logs && !band.marginal())) radius = std::min(radius,b-w);
  const bool near = in && std::abs(z.imag()) < radius;
  const double factor = !near ? 0 : logs ? edge_factor(band,w)*std::exp(log_scale) : std::pow(w-a,lp)*std::pow(b-w,rp);
  Sum sum;
  auto part = [&](double lo, double hi, bool subtract) {
    if (hi <= lo) return;
    sum += edge_integral(band,lo,hi,[&](double l, double r, double weight, double jac) {
      const double delta = l < r ? (lo-w)+l : (hi-w)-r;
      const auto y = p.at(((lo-p.a)+l)/(p.b-p.a),((p.b-hi)+r)/(p.b-p.a));
      if (y == 0.) return Complex{};
      const double e = l < r ? (lo-origin)+l : (hi-origin)-r;
      const auto numerator = y*std::pow(e,int(order));
      const Complex denominator(-delta,z.imag());
      if (subtract) {
        if (delta == 0.) return Complex{};
        // Even far from w a small onset power can leave almost equal
        // factors. Near a threshold use its own distance, not w-a+delta.
        const auto log_change = [](double d, double base, double distance) {
          return std::abs(d) < .5*base ? std::log1p(d/base) : std::log(distance/base);
        };
        const double dl = (lo-a)+l, dr = (b-hi)+r;
        const auto side = [&](double power, unsigned opposite_log, double d, double base,
                              double other, double u, double v) {
          if (opposite_log && power < 0 && base < .1*(b-a))
            return (power+opposite_log)*log_change(d,base,u)
                 + opposite_log*log_onset_change(base/(b-a),u/(b-a),d/(b-a));
          double change = power ? power*log_change(d,base,u) : 0.;
          if (opposite_log) {
            const double at_w = edge_log(other,base);
            change += opposite_log*(std::abs(d) < .5*std::min(base,other)
              ? std::log1p(-std::log1p(-d/other)/at_w) : std::log(edge_log(v,u)/at_w));
          }
          return change;
        };
        const auto inverse_log = [&](double change, double base, double other, int order) {
          if (!std::isfinite(change)) return -change;
          return -change+order*std::log1p(-change/(1+edge_log(base,other)));
        };
        const double change = band.left_log < 0 ? inverse_log(log_change(delta,w-a,dl),w-a,b-w,band.left_log) :
                              band.right_log < 0 ? inverse_log(log_change(-delta,b-w,dr),b-w,w-a,band.right_log) :
                              side(lp,band.right_log,delta,w-a,b-w,dl,dr)
                             +side(rp,band.left_log,-delta,b-w,w-a,dr,dl);
        if (std::abs(change) < 1.) return numerator*(-std::expm1(-change))*(weight/denominator);
        if (left && jac) jac /= std::sqrt((lo-a)+l);
        if (right && jac) jac /= std::sqrt((b-hi)+r);
        weight -= jac*factor;
      }
      return numerator*weight/denominator;
    },0.,0.,0.,subtract ? radius : std::min(std::abs(z-lo),std::abs(z-hi)),log_scale);
  };
  if (left || right) {
    sum += factor*root_panel(p,left,z,order,origin);
    if (lp || rp) {
      part(p.a,w,true);
      part(w,p.b,true);
    }
  } else if (near) {
    const auto local = p.clip(std::max(p.a,std::min(w-radius,std::nextafter(w,p.a))),
                              std::min(p.b,std::max(w+radius,std::nextafter(w,p.b))));
    sum += factor*panel(local.a,local.b,local.l,local.r,local.s,z,order,origin);
    part(p.a,local.a,false);
    part(local.a,w,true);
    part(w,local.b,true);
    part(local.b,p.b,false);
  } else if (band.marginal() && (band.left_log < 0 ? p.a == a : p.b == b)) {
    // At very small complex offsets the resolvent changes on a narrow
    // interval of the inverse-log variable. Split there before mapping it.
    const double d = std::abs(z-(band.left_log < 0 ? a : b));
    const double cut = band.left_log < 0 ? a+d : b-d;
    if (p.a < cut && cut < p.b) {
      part(p.a,cut,false);
      part(cut,p.b,false);
    } else part(p.a,p.b,false);
  } else part(p.a,p.b,false);
  return sum.value();
}

inline void add_band_transform(Sum &total, const Band &band, const Piece &p, Complex z, unsigned order, double origin) {
  const double a = band.grid.front(), b = band.grid.back(), h = p.b-p.a;
  if ((!order || z != origin) && !band.regular()) {
    constexpr double inf = std::numeric_limits<double>::infinity();
    const double gap = std::min(p.a == a ? std::abs(z-a) : inf,p.b == b ? std::abs(z-b) : inf);
    const bool subnormal = (band.left_log || band.right_log) && std::fpclassify(gap) == FP_SUBNORMAL;
    if (subnormal)
      warn("Band threshold",h/gap,"at z=",z,", subnormal distance ",gap,
           " to a band edge. Check energy units and frequency precision.");
    else if (z.real() >= p.a && z.real() <= p.b) {
      const double d = std::min(p.a == a && band.divergent(true) && p.l != 0. ? std::abs(z-a) : h,
                                p.b == b && band.divergent(false) && p.r != 0. ? std::abs(z-b) : h);
      if (d < resolution*h)
        warn("Band threshold",h/d,"at z=",z,", distance ",d," to a divergent edge is tiny compared with panel width ",
             h,". Check the threshold energy and frequency precision.");
    }
    if (!band.left_power && !band.right_power && (!band.left_log || !band.right_log)) {
      const bool left = band.left_log != 0;
      const double distance = std::abs(z-(left ? a : b));
      if (distance > 0 && distance < h/4 && (left ? p.a == a : p.b == b)) {
        log_panel(total,band,p,left,z,order,origin);
        return;
      }
    }
    // At a subnormal distance the quadrature Jacobian can round to zero
    // before division by z-E. Scale energies by an exact power of two,
    // keeping the density in its original units inside the quadrature.
    if (subnormal) {
      constexpr double scale = 0x1p128;
      const Band scaled({a*scale,b*scale},{1.,1.},band.left_power,band.right_power,
                        Interpolation::linear,{},band.left_log,band.right_log);
      const Piece piece{p.a*scale,p.b*scale,p.l,p.r,p.s};
      const double correction = -(band.left_power+band.right_power)*std::log(scale);
      total += band_transform(scaled,piece,z*scale,order,origin*scale,correction)/std::pow(scale,int(order));
      return;
    }
  }
  total += band_transform(band,p,z,order,origin);
}
} // namespace detail
} // namespace zeleno
