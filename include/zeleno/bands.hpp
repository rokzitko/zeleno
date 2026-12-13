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

  BandData(std::vector<double> x, std::vector<Value> y, double p, double q, Interpolation method,
           std::optional<Interval> range)
      : grid(std::move(x)), density(std::move(y)), left_power(p), right_power(q), interpolation(method) {
    check_grid(grid);
    window = range.value_or(Interval{grid.front(),grid.back()});
    validate();
  }
  void validate() const {
    check_grid(grid);
    require(density.size() == grid.size(), "Mesh and prefactor lengths differ");
    require(left_power > -1 && right_power > -1 && std::isfinite(left_power) && std::isfinite(right_power),
            "Band edge powers must be finite and greater than -1");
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
  bool regular() const { return left_power == 0 && right_power == 0; }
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
       Interpolation interpolation = Interpolation::linear, std::optional<Interval> window = {})
      : BandData(std::move(energy),std::move(density),left_power,right_power,interpolation,window) {}
  template<std::same_as<double> T>
  Band(std::vector<double> energy, const std::vector<T> &density, double left_power = 0., double right_power = 0.,
       Interpolation interpolation = Interpolation::linear, std::optional<Interval> window = {})
      : Band(std::move(energy),std::vector<Complex>(density.begin(),density.end()),left_power,right_power,
             interpolation,window) {}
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

inline double edge_factor(const Band &band, double e) {
  const double a = e-band.grid.front(), b = band.grid.back()-e;
  if ((a == 0 && band.left_power < 0) || (b == 0 && band.right_power < 0))
    throw std::domain_error("Divergent band edge");
  return std::pow(a,band.left_power)*std::pow(b,band.right_power);
}

// Double-exponential quadrature on a panel, accumulated from each end.
// The two distances are kept separately, even when E rounds to an edge.
// Include the Jacobian in the exponent before forming a divergent weight.
template<class B, class F>
Complex edge_integral(const B &band, double a, double b, F f, double atol = 0.,
                      double left_divisor = 0., double right_divisor = 0., double distance = 1.) {
  const double h = b-a, p = band.left_power, q = band.right_power;
  const double l = a-band.grid.front(), r = band.grid.back()-b;
  const double logh = std::log(h);
  Complex prev = 0;
  for (double step = .5; step >= 1./4096; step *= .5) {
    Sum sum;
    double amplitude = 0;
    // Sum reflected halves in their own local order. A symmetric pair
    // must cancel exactly at zero, including at a Dyson crossing.
    for (bool right : {false,true}) {
      Sum half;
      // Include a possible 1/distance kernel before truncating the tail.
      // At a soft edge fold 1/(E-a) directly into the Jacobian.
      const double rate = right ? (1-right_divisor)+(r == 0 ? q : 0.)
                                : (1-left_divisor)+(l == 0 ? p : 0.);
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
        const double dl = h*(right ? v : u), dr = h*(right ? u : v);
        const double lv = logh-std::log1p(t);
        const double ll = l == 0 ? lv : std::log(l+dl);
        const double lr = r == 0 ? lv : std::log(r+dr);
        const double jac = (i ? step : step/2)*pi*std::cosh(s)*v*v;
        const double weight = jac*std::exp(logh+rate*arg+((p-left_divisor)*ll+(q-right_divisor)*lr));
        const Complex value = f(dl,dr,weight,jac*h*t);
        amplitude += std::abs(value);
        half += value;
      }
      sum += half.value();
    }
    const auto result = sum.value();
    if (step <= .125 && std::abs(result-prev) <= atol+3e-14*amplitude) return result;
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

// Integral of the weighted polynomial divided by sqrt(distance to edge).
// Orient t in [0,1] away from the edge. For |q| < 1/4 obtain J0 by
// subtracting the tail [1,infinity) from the half-line integral; then
// J_k = q J_{k-1} - 1/(k-1/2). Keep the finite real part at the rim.
inline Complex root_panel(const Piece &p, bool left, Complex z, unsigned order, double origin) {
  const double edge = left ? p.a : p.b, width = left ? p.b-p.a : p.a-p.b;
  const Complex q = (z-edge)/width;
  const auto l = left ? p.l : p.r, r = left ? p.r : p.l;
  const auto a = left ? p.s.l : p.s.r, b = left ? p.s.r : p.s.l;
  std::array<Complex,6> c{l,r-l+a,b-2.*a,a-b};
  unsigned degree = a == 0. && b == 0. ? 1 : 3;
  for (unsigned n = 0; n < order; ++n) {
    for (unsigned j = ++degree; j > 0; --j) c[j] = (edge-origin)*c[j]+width*c[j-1];
    c[0] *= edge-origin;
  }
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

inline Complex band_transform(const Band &band, const Piece &p, Complex z, unsigned order, double origin) {
  if (band.regular()) return panel(p.a,p.b,p.l,p.r,p.s,z,order,origin);
  const double w = z.real(), a = band.grid.front(), b = band.grid.back();
  if (order && z == origin) return -band_moment(band,p,order-1,1.,origin);
  if (z == a && p.a == a && (band.left_power > 0 || p.l == 0.))
    return -divided_integral(band,p,true,[&](double l) { return std::pow((a-origin)+l,int(order)); });
  if (z == b && p.b == b && (band.right_power > 0 || p.r == 0.))
    return divided_integral(band,p,false,[&](double r) { return std::pow((b-origin)-r,int(order)); });
  const double h = p.b-p.a;
  const bool in = w >= p.a && w <= p.b;
  if (in) {
    const double d = std::min(p.a == a && band.left_power < 0 && p.l != 0. ? std::abs(z-a) : h,
                              p.b == b && band.right_power < 0 && p.r != 0. ? std::abs(z-b) : h);
    if (d < resolution*h)
      warn("Band threshold",h/d,"at z=",z,", distance ",d," to a divergent edge is tiny compared with panel width ",
           h,". Check the threshold energy and frequency precision.");
  }
  // An inverse square root has a divergent imaginary part but a finite
  // principal value. Integrate that factor exactly, subtracting only
  // the smooth opposite-edge factor in the quadrature below.
  const bool left = in && p.a == a && band.left_power == -.5 && std::abs(z.imag()) < w-a && std::abs(z-a) < h/4;
  const bool right = in && p.b == b && band.right_power == -.5 && std::abs(z.imag()) < b-w && std::abs(z-b) < h/4;
  const double lp = left ? 0. : band.left_power, rp = right ? 0. : band.right_power;
  // Subtract the edge factor at the real projection only locally. Near a
  // coherence peak this factor can dwarf the integral on the rest of the
  // panel, especially if Im z exceeds the distance to the threshold.
  double radius = h;
  if (lp) radius = std::min(radius,w-a);
  if (rp) radius = std::min(radius,b-w);
  const bool near = in && std::abs(z.imag()) < radius;
  const double factor = near ? std::pow(w-a,lp)*std::pow(b-w,rp) : 0;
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
        const double change = (lp ? lp*log_change(delta,w-a,(lo-a)+l) : 0.)
                            + (rp ? rp*log_change(-delta,b-w,(b-hi)+r) : 0.);
        if (std::abs(change) < 1.) return numerator*weight*(-std::expm1(-change)/denominator);
        if (left && jac) jac /= std::sqrt((lo-a)+l);
        if (right && jac) jac /= std::sqrt((b-hi)+r);
        weight -= jac*factor;
      }
      return numerator*weight/denominator;
    },0.,0.,0.,subtract ? radius : std::min(std::abs(z-lo),std::abs(z-hi)));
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
  } else part(p.a,p.b,false);
  return sum.value();
}
} // namespace detail
} // namespace zeleno
