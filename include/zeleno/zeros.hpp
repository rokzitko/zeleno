// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "bath.hpp"
#include "discretization.hpp"

namespace zeleno {

struct InverseZero {
  double energy, left_power, right_power, weight;
  double left_coefficient, right_coefficient;
};

namespace detail {
struct ZeroSide {
  double power = std::numeric_limits<double>::infinity(), coefficient = 0.;
  bool logarithmic = false;
};

// Taylor coefficients in the distance from a node. Include a stationary
// zero of the interpolant, not just the explicitly supplied edge power.
inline void zero_side(ZeroSide &side, const Band &b, const Piece &p, bool left) {
  const auto [v,n] = edge_polynomial(p,left,0,0.);
  unsigned k = 0;
  while (k <= n && v[k] == 0.) ++k;
  if (k > n) return;
  const double e = left ? p.a : p.b, w = b.grid.back()-b.grid.front();
  const bool edge = e == (left ? b.grid.front() : b.grid.back());
  const double power = k+(edge ? b.onset(left) : 0.);
  if (power > side.power) return;
  const double f = edge ? std::pow(w,left ? b.right_power-b.right_log : b.left_power-b.left_log) : edge_factor(b,e);
  if (power < side.power) side = {power,0.,false};
  side.coefficient += f*v[k].real()/std::pow(p.b-p.a,int(k));
  side.logarithmic |= edge && (left ? b.left_log : b.right_log);
}

// At an actual zero, the atom is the reciprocal of the inverse-square
// integral, or zero when it diverges. Fold all vanishing factors into the
// quadrature exponent before squaring any small denominators.
inline double inverse_slope(const Spectrum &s, double e, bool dyson) {
  Sum total;
  if (dyson) total += 1.;
  for (auto p : s.poles()) if (p.weight != 0.) total += p.weight/(e-p.energy)/(e-p.energy);
  for (const auto &b : s.bands()) {
    const auto d = slopes(b.grid,b.density,b.interpolation);
    b.panels([&](size_t j, double l, double u) {
      if (b.density[j-1] == 0. && b.density[j] == 0.) return;
      const auto p = piece(b,d,j,l,u);
      if (e == l || e == u) {
        const auto [v,n] = edge_polynomial(p,e == l,0,0.);
        const int k = v[0] != 0. ? 0 : v[1] != 0. ? 1 : 2;
        const double h = u-l;
        total += edge_integral(b,l,u,[&](double x, double y, double weight, double) {
          const double t = (e == l ? x : y)/h;
          Complex c = v[n];
          for (int i = int(n)-1; i >= k; --i) c = c*t+v[i];
          return weight*c/std::pow(h,k);
        },0.,e == l ? 2-k : 0,e == u ? 2-k : 0);
      } else {
        const bool left = u < e;
        total += band_gap_panel(b,l,u,left,left ? e-u : l-e,(left ? p.r : p.l).real(),
                                (left ? p.l : p.r).real(),(left ? p.s.r : p.s.l).real(),
                                (left ? p.s.l : p.s.r).real(),false).minus_derivative;
      }
    });
  }
  const double v = total.value().real();
  require(v > 0,"Unresolved embedded zero slope");
  return v;
}

inline const InverseZero *zero_at(std::span<const InverseZero> roots, double e) {
  for (const auto &q : roots) if (q.energy == e) return &q;
  return nullptr;
}

// Add G(e) to the same accumulator as the level and frequency. Rounding
// even one subtotal can turn a detuned resonance into a threshold atom.
inline double add_node_value(Sum &sum, const Spectrum &s, double e, Complex factor, Sum *numerical = nullptr) {
  double scale = 0.;
  auto residual = [](double x, double y, double v) {
    return std::abs(x) >= std::abs(y) ? (x-v)+y : (y-v)+x;
  };
  auto quotient = [&](Complex v, double d, double low, Complex multiplier, Complex correction = 0.) {
    const Complex q = v/d;
    const Complex rem(std::fma(-q.real(),d,v.real()),std::fma(-q.imag(),d,v.imag()));
    subtract_product(sum,-multiplier,q);
    sum += multiplier*((rem-low*q)/d)+correction*q;
    scale += std::abs(multiplier*q);
  };
  for (auto [x,v] : s.poles()) if (v != 0.) quotient(v,e-x,residual(e,-x,e-x),factor);
  for (const auto &b : s.bands()) {
    auto add = [&](const Piece &p) {
      const double l = p.a, u = p.b;
      // Retain the division residual also for the elementary inverse
      // moments of a one-sided power law, e.g. integral E^2 dE = 1/3.
      const bool left = e == l;
      if ((b.regular() && ((left && p.l == 0.) || (e == u && p.r == 0.))) ||
          (!b.left_log && !b.right_log &&
           ((left && e == b.grid.front() && !b.right_power && b.left_power > 0) ||
            (e == u && e == b.grid.back() && !b.left_power && b.right_power > 0)))) {
        const double power = left ? b.left_power : b.right_power;
        const double h = u-l, low = residual(u,-l,h);
        double high = 1., error = 0.;
        const bool integral = power <= 32 && power == std::floor(power);
        if (integral) {
          for (int k = 0; k < int(power); ++k) {
            const double next = high*h;
            error = std::fma(high,h,-next)+high*low+error*h;
            high = next;
          }
        } else high = std::pow(h,power);
        const auto sign = left ? -factor : factor;
        auto term = [&](Complex v, unsigned k) {
          if (v == 0.) return;
          const double den = power+k;
          quotient(v,den,residual(power,k,den),sign*high,sign*error);
          if (numerical && !integral && (h != 1. || low != 0.)) *numerical += sign*high*(v/den);
        };
        // Integrate the interpolation terms separately: forming the
        // coefficient end-start first can lose the entire far endpoint.
        const auto start = left ? p.l : p.r, end = left ? p.r : p.l;
        term(start,0);
        if (start != end) {
          term(-start,1);
          term(end,1);
        }
        if (p.s.l != 0. || p.s.r != 0.) {
          // t(1-t)[(1-t)a+tb], with t measured from the node.
          const auto a = left ? p.s.l : p.s.r, b = left ? p.s.r : p.s.l;
          term(a,1);
          term(-2.*a,2);
          term(b,2);
          term(a,3);
          term(-b,3);
        }
      } else {
        const auto value = band_transform(b,p,e,0,0.);
        if (numerical) *numerical += factor*value;
        subtract_product(sum,-factor,value);
        scale += std::abs(factor*value);
      }
    };
    // Redundant knots must not turn an elementary inverse moment into
    // a sum of quadratures with independent rounding errors.
    const auto v = b.density.front();
    if (std::ranges::all_of(b.density,[&](auto y) { return y == v; })) {
      if (v != 0.) add({b.window.first,b.window.second,v,v,{}});
    } else {
      const auto d = slopes(b.grid,b.density,b.interpolation);
      b.panels([&](size_t j, double l, double u) {
        if (b.density[j-1] != 0. || b.density[j] != 0.) add(piece(b,d,j,l,u));
      });
    }
  }
  return scale;
}
} // namespace detail

// No level: zeros of G and residues of -1/G. With a level: zeros of
// x-level-Delta and residues of its reciprocal. Open gaps are separate.
inline std::vector<InverseZero> embedded_zeros(const Spectrum &s, std::optional<double> level = {}) {
  detail::positive_measure(s);
  if (level) detail::require(std::isfinite(*level),"Nonfinite impurity level");
  std::vector<double> candidates;
  for (const auto &b : s.bands()) b.panels([&](size_t j, double l, double r) {
    if (b.density[j-1] == 0. && b.density[j] == 0.) return;
    if ((l == b.grid[j-1] && b.density[j-1] == 0.) || (l == b.grid.front() && b.onset(true) > 0))
      candidates.push_back(l);
    if ((r == b.grid[j] && b.density[j] == 0.) || (r == b.grid.back() && b.onset(false) > 0))
      candidates.push_back(r);
  });
  detail::unique_grid(candidates);
  std::vector<InverseZero> roots;
  for (double e : candidates) {
    if (std::ranges::any_of(s.poles(),[&](auto p) { return p.energy == e && p.weight != 0.; })) continue;
    try { if (s.continuum(e) != 0.) continue; }
    catch (const std::domain_error &) { continue; }
    detail::Sum detuning, numerical;
    if (level) {
      detuning += *level;
      detuning += -e;
    }
    const double scale = detail::add_node_value(detuning,s,e,1.,&numerical)+(level ? std::abs(*level-e) : 0.);
    const auto value = detuning.value();
    if (std::abs(value) > 32*std::numeric_limits<double>::epsilon()*scale) continue;
    // A rounded quadrature result cannot certify equality with a level.
    // Reflected panels can still cancel each other independently.
    if (value != 0. || numerical.value() != 0.)
      throw std::runtime_error("Unresolved detuning at a soft spectral zero");
    detail::ZeroSide left, right;
    for (const auto &b : s.bands()) {
      const auto d = detail::slopes(b.grid,b.density,b.interpolation);
      b.panels([&](size_t j, double l, double u) {
        if (l == e) detail::zero_side(right,b,detail::piece(b,d,j,l,u),true);
        if (u == e) detail::zero_side(left,b,detail::piece(b,d,j,l,u),false);
      });
    }
    const double power = std::min(left.power,right.power);
    detail::require(power > 0 && std::isfinite(power) && !left.logarithmic && !right.logarithmic,
                    "Unresolved or logarithmically modified soft zero");
    const double w = power > 1 ? 1/detail::inverse_slope(s,e,level.has_value()) : 0.;
    roots.push_back({e,left.power,right.power,w,left.coefficient,right.coefficient});
  }
  return roots;
}

namespace detail {
// For t=(d/h)^delta write D(t)/D(0) = 1 - q exp(i phi) t.
// Integrating 1/|D(t)|^2 from 0 to t gives powers t^(n+1) with
// coefficients proportional to q^n sinc((n+1) phi). Keep n=0 exactly.
// On n=1,2,... the geometric weight has the Meixner Jacobi matrix
// below. Gaussian quadrature avoids O(1/delta) separate power bands.
inline std::vector<Pole> crossover_rule(Complex ratio) {
  const double q = std::abs(1.-ratio), phi = std::abs(std::arg(1.-ratio));
  const double gap = (2*ratio.real()-std::norm(ratio))/(1+q); // 1-q near q=1
  require(gap > 0,"Unresolved inverse power-law scale");
  std::vector<double> a, b;
  for (int j = 0; j < 8; ++j) {
    a.push_back((1+j*(1+q))/gap);
    if (j) b.push_back(j*std::sqrt(q)/gap);
  }
  auto rule = jacobi_spectrum(1.,std::move(a),std::move(b)).poles();
  for (auto &[n,w] : rule) {
    const double x = (1+n)*phi;
    // Drop the oscillatory tail rather than creating signed components.
    if (x >= pi) w = 0.;
    else if (x) w *= std::sin(x)/x;
  }
  return rule;
}

// Tabulate one side of a soft zero. The leading denominator on either
// side depends on BOTH one-sided densities, even if they are unequal.
template<class F>
void singular_band(std::vector<Band> &out, const Spectrum &s, const InverseZero &q, bool dyson,
                   std::vector<double> x, F sample, Accuracy tol) {
  const double e = q.energy;
  const bool right = x.front() == e;
  const double other = right ? x.back() : x.front(), width = std::abs(other-e);
  const double r = std::min(q.left_power,q.right_power), p = right ? q.right_power : q.left_power;
  const double a = q.left_power == r ? q.left_coefficient : 0.;
  const double b = q.right_power == r ? q.right_coefficient : 0.;
  const double c = right ? q.right_coefficient : q.left_coefficient;
  const double sign = dyson ? 1. : -1.;
  double radius = width;
  auto neighbor = [&](double v) { if (v != e) radius = std::min(radius,std::abs(v-e)); };
  for (auto line : s.poles()) neighbor(line.energy);
  for (const auto &band : s.bands()) {
    neighbor(band.window.first);
    neighbor(band.window.second);
    for (double v : band.grid) neighbor(v);
  }
  const double exponent = p-2*std::min(1.,r);
  const bool marginal = r == 1. && p == 1.;
  const double delta = std::abs(r-1.);
  const bool crossover = p == r && delta > 0. && delta < (e == 0. ? .05 : .2);
  const auto base = dyson ? s*(-1.) : s;
  auto slope = [&](double v) { return deflated(base.bands(),base.poles(),e,v)-(dyson ? 1. : 0.); };
  double leading = c*q.weight*q.weight;
  if (r < 1.) {
    const double t = pi*std::min(r,1-r);
    leading = c*std::pow(std::sin(t)/pi,2)/(std::pow(a-b,2)+4*a*b*std::pow(std::sin(pi*r/2),2));
  }
  const Band factor({x.front(),x.back()},{1.,1.},right ? exponent : 0.,right ? 0. : exponent,
                    Interpolation::linear,{},right && marginal ? -2 : 0,!right && marginal ? -2 : 0);
  if (marginal) {
    // At r=1, G(e+d)/d = C log|d| + B - i pi c + o(1).
    // Match both the density and the integral of this asymptote on
    // the unresolved inner interval, without assigning it a point mass.
    // At the origin the logarithmic crossover can be resolved over
    // hundreds of decades. Away from zero the local spacing limits it.
    double edge = e+std::copysign(radius*1e-10,other-e);
    if (e == 0.) {
      for (int j = 0; j < 32 && std::abs(edge) > 1e-220; ++j) {
        x.push_back(edge);
        edge *= 1e-6;
      }
    }
    const double h = std::abs(edge-e);
    require(h > 0 && h < radius/4,"Unresolved marginal zero at this energy scale");
    const auto d = slope(edge);
    const double mass = std::atan2(pi*c,-d.real())/(pi*(a+b));
    const double ell = mass*std::norm(d)/c;
    const double end = e+std::copysign(std::exp(std::log(h)+ell-1),other-e);
    require(ell >= 1 && std::isfinite(end),"Unresolved inverse-logarithmic scale");
    const double y = sign*mass*ell;
    out.emplace_back(std::vector<double>{std::min(e,end),std::max(e,end)},std::vector<Complex>{y,y},
                     factor.left_power,factor.right_power,Interpolation::linear,
                     Interval{std::min(e,edge),std::max(e,edge)},factor.left_log,factor.right_log);
    std::erase_if(x,[&](double v) { return std::abs(v-e) < h; });
    x.push_back(edge);
  } else if (crossover) {
    // At powers close to one the crossover extends below the available
    // energy resolution. Away from the origin allow for the local spacing.
    std::erase(x,e);
    if (e == 0.) {
      for (int j = 1; j <= 24; ++j) x.push_back(std::copysign(radius*std::pow(1e-5,j),other));
    } else {
      const double h = std::max(radius*1e-12,128*std::abs(std::nextafter(e,other)-e));
      require(h < radius*1e-6,"Unresolved inverse power-law crossover; center the zero at the origin");
      x.push_back(e+std::copysign(h,other-e));
    }
  } else if (exponent < -.5) {
    for (double h = radius*1e-5; h > 0 && h >= radius*1e-135; h *= 1e-5) {
      const double v = e+std::copysign(h,other-e);
      if (v == e || std::pow(h/radius,1+exponent) < tol.rtol*1e-3) break;
      x.push_back(v);
    }
  }
  unique_grid(x);
  // When only the opposite side is linear the residual prefactor tends
  // to zero as 1/log²(d). Its mass on a panel of width h scales at most
  // as h^(p-1), so relax the absolute test by half that power.
  const double rate = r == 1. && p > 1. ? .5*std::min(1.,p-1) : 0.;
  auto [grid,y] = tabulate(x,[&](double v) -> Complex {
    if (v == e) return sign*leading;
    const double h = std::abs(v-e);
    if (h >= radius/4) return sample(v)/edge_factor(factor,v);
    const auto d = slope(v);
    return sign*(base.continuum(v)/h)/(h*edge_factor(factor,v))/std::norm(d);
  },tol,true,e,rate);
  if (crossover) {
    // With t=(d/h)^delta the inner measure is proportional to dt/|D(t)|².
    // Keeping the nonanalytic and linear terms in G gives a straight line
    // from D0 to D1. Its mean inverse square is theta/(|D0 D1| sin theta).
    const double edge = right ? grid.front() : grid.back();
    const double last = sign*(right ? y.front() : y.back()).real();
    const Complex d0 = r > 1. ? Complex(-1/q.weight) :
      pi*Complex(-(c*std::cos(pi*delta)+(right ? a : b))/std::sin(pi*delta),right ? -c : c);
    const double h = std::abs(edge-e);
    const auto ratio = slope(edge)*std::pow(h,std::max(0.,1-r))/d0;
    const double theta = std::abs(std::arg(ratio));
    const double mean = std::sqrt(leading)*std::sqrt(last)*(theta ? theta/std::sin(theta) : 1.);
    require(h > 0 && leading < mean && mean < last,"Unresolved inverse power-law crossover");
    // Normalize the quadrature for the primitive and its slope at t=1:
    // sum w = mean-leading, sum n*w = last-mean. This preserves both
    // inner mass and endpoint density without rounding any d to zero.
    const auto rule = crossover_rule(ratio);
    double m0 = 0., m1 = 0.;
    for (auto [n,w] : rule) {
      m0 += w.real();
      m1 += n*w.real();
    }
    require(m0 > 0 && m1 > 0,"Unresolved inverse power-law quadrature");
    const double scale = (last-mean)/(mean-leading)*m0/m1;
    auto add = [&](double power, double value) {
      const double v = sign*value*std::pow(h,exponent-power);
      out.emplace_back(std::vector<double>{std::min(e,edge),std::max(e,edge)},std::vector<Complex>{v,v},
                       right ? power : 0.,right ? 0. : power);
    };
    add(exponent,leading);
    for (auto [n,w] : rule) if (w.real() > 0.) {
      const double k = scale*n;
      add(exponent+delta*k,(1+k)*w.real()*(mean-leading)/m0);
    }
  }
  const auto window = Interval{grid.front(),grid.back()};
  Band active = factor;
  active.window = window;
  out.push_back(replace_table(active,std::move(grid),std::move(y)));
}
} // namespace detail
} // namespace zeleno
