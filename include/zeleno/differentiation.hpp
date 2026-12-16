// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"

namespace zeleno {
namespace detail {

// Differentiate a Cauchy transform by parts. Inside a band this evaluates
// the boundary derivative, not a quadrature of a nonintegrable double pole.
// For factored bands use Q=(E-a)(b-E) to keep (Q A)' integrable at both edges.
inline Complex band_derivative(const Band &b, Complex z) {
  const auto d = slopes(b.grid,b.density,b.interpolation);
  const double a = b.grid.front(), r = b.grid.back();
  // Near a soft algebraic edge e, A' is already integrable there.
  // Use only Q=E-other: dividing a cancellation by z-e loses the
  // derivative when the frequency is very close to the node.
  const bool left = std::abs(z-a) < std::abs(z-r);
  const double other = left ? r : a, power = left ? b.left_power : b.right_power;
  const bool soft = !b.left_log && !b.right_log && power >= .01 &&
                    std::abs(z-(left ? a : r)) < (r-a)/4;
  std::optional<Band> reduced;
  if (soft) reduced.emplace(std::vector<double>{a,r},std::vector<Complex>{1.,1.},
                            left ? power-1 : b.left_power,left ? b.right_power : power-1);
  const Complex q = b.regular() ? 1. : soft ? z-other : (z-a)*(r-z);
  require(q != 0. && z != b.window.first && z != b.window.second,
          "Boundary derivative at a band endpoint requires a one-sided limit");
  Sum result, jump;
  b.panels([&](size_t j, double l, double u) {
    const auto p = piece(b,d,j,l,u);
    const auto h = u-l;
    const auto c = 3.*(p.s.r-p.s.l)/h;
    // At a shared Steffen knot use the common slope. Reconstructing it
    // from two rounded cubics can create a spurious logarithmic jump.
    const auto dl = !d.empty() && l == b.grid[j-1] ? d[j-1] : (p.r-p.l+p.s.l)/h;
    const auto dr = !d.empty() && u == b.grid[j] ? d[j] : (p.r-p.l-p.s.r)/h;
    const Piece df{l,u,dl,dr,{c,c}};
    if (z == l) jump += df.l;
    if (z == u) jump += -df.r;
    if (b.regular()) result += panel(l,u,df.l,df.r,df.s,z,0,0.);
    else if (soft) {
      result += band_transform(b,df,z,1,other);
      result += (left ? power : -power)*band_transform(*reduced,p,z,1,other);
      const double opposite = left ? b.right_power : b.left_power;
      if (opposite) result += opposite*band_transform(b,p,z,0,0.);
    } else {
      auto H = [&](const Band &band, const Piece &v, unsigned n, double center) {
        Sum s;
        add_band_transform(s,band,v,z,n,center);
        return s.value();
      };
      // Q(E)=(E-a)[(r-z)+(z-E)]. Use only first powers: squaring
      // the distance on logarithmic panels can underflow before it
      // cancels the scale of the derivative of the prefactor.
      if (l-a < r-u) result += (r-z)*H(b,df,1,a)+band_moment(b,df,1,1.,a);
      else result += (a-z)*H(b,df,1,r)+band_moment(b,df,1,1.,r);
      result += -(1+b.left_power)*H(b,p,1,r)-(1+b.right_power)*H(b,p,1,a);
      if (b.left_log || b.right_log) {
        Band t({a,r},{1.,1.},b.left_power,b.right_power,Interpolation::linear,{},b.left_log,b.right_log);
        if (b.left_log) {
          --t.left_log;
          result += double(b.left_log)*H(t,p,1,r);
          ++t.left_log;
        }
        if (b.right_log) {
          --t.right_log;
          result += double(b.right_log)*H(t,p,1,a);
        }
      }
      result += -band_moment(b,p,0,1.,0.);
      result += ((z-a)+(z-r))*H(b,p,0,0.);
    }
    auto endpoint = [&](double e, Complex y) {
      if (y == 0. || (!b.regular() && (e == a || e == r))) return Complex{};
      return y*(b.regular() ? 1. : (soft ? e-other : (e-a)*(r-e))*edge_factor(b,e))/(z-e);
    };
    if (l == b.window.first) result += endpoint(l,p.l);
    if (u == b.window.second) result += -endpoint(u,p.r);
  });
  require(jump.value() == 0.,"Derivative at a kink in the spectral density");
  return checked(result.value()/q);
}

// On the same analytic branch integrate G' over the short segment.
inline Complex short_difference(const Band &b, Complex z, Complex w) {
  auto pair = [&](double t) {
    return band_derivative(b,z+(w-z)*(.5-.5*t))+band_derivative(b,z+(w-z)*(.5+.5*t));
  };
  return .17392742256872693*pair(.8611363115940526)+.32607257743127307*pair(.3399810435848563);
}

// Weighted differences are needed only well outside the spectrum, for
// the derivative of the centered remainder of an inverse.
inline Complex spectral_difference(const Spectrum &s, Complex z, Complex w, unsigned order = 0, double center = 0.) {
  Sum sum;
  for (auto [e,v] : s.poles()) if (v != 0.) {
    require(z != e && w != e,"Divided difference at a pole");
    for (unsigned k = 0; k < order; ++k) v *= e-center;
    sum += -v/(z-e)/(w-e);
  }
  for (const auto &b : s.bands()) {
    if (std::ranges::all_of(b.density,[](Complex v) { return v == 0.; })) continue;
    const auto [l,r] = b.window;
    auto distance = [&](Complex x) { return std::abs(x-std::clamp(x.real(),l,r)); };
    const double gap = std::min(distance(z),distance(w));
    if (order || gap > (r-l)/4) {
      const auto d = slopes(b.grid,b.density,b.interpolation);
      b.panels([&](size_t j, double a, double c) {
        if (b.density[j-1] == 0. && b.density[j] == 0.) return;
        const auto p = piece(b,d,j,a,c);
        auto part = [&](double lo, double hi) {
          if (hi <= lo) return;
          sum += band_integral(b,p.clip(lo,hi),[&](double u, double v) {
            const auto den = [&](Complex x) { return u < v ? (x-lo)-u : (x-hi)+v; };
            const double x = u < v ? (lo-center)+u : (hi-center)-v;
            return -(order == 0 ? 1. : order == 1 ? x : x*x)/den(z)/den(w);
          });
        };
        // Put a narrow off-axis peak at a quadrature endpoint.
        const double x = std::clamp(std::min(z.real(),w.real()),a,c);
        const double y = std::clamp(std::max(z.real(),w.real()),a,c);
        part(a,x);
        part(x,y);
        part(y,c);
      });
    } else if (z == w) sum += band_derivative(b,z);
    else {
      // Crossing the cut calls for the full jump.
      double radius = std::min(std::abs(z-l),std::abs(z-r));
      size_t knot = 0;
      for (size_t j = 1; j+1 < b.grid.size(); ++j) {
        const double e = b.grid[j], d = std::abs(z-e);
        if (l < e && e < r && d < radius) {
          radius = d;
          knot = j;
        }
      }
      const bool same = (z.imag() < 0) == (w.imag() < 0) ||
                        std::max(z.real(),w.real()) < l || std::min(z.real(),w.real()) > r;
      if (same && std::abs(w-z) < .02*radius) {
        sum += short_difference(b,z,w);
      } else {
        const std::span<const Band> one(&b,1);
        if (same && knot && b.density[knot] != 0.) {
          const double e = b.grid[knot];
          const double width = std::min(e-std::max(l,b.grid[knot-1]),std::min(r,b.grid[knot+1])-e);
          if (std::max(radius,std::abs(w-e)) < .005*width) {
            // Separate the smooth background without altering the Steffen
            // slopes. The remaining prefactor vanishes at the knot, so
            // even a true slope change can be integrated by division.
            const auto v = b.density[knot];
            const Band background({b.grid.front(),b.grid.back()},{v,v},b.left_power,b.right_power,
                                  Interpolation::linear,b.window,b.left_log,b.right_log);
            sum += short_difference(background,z,w);
            auto variation = [&](Complex x) {
              return x == e ? Complex{} : (x-e)*deflated(one,{},e,x,v);
            };
            sum += (variation(z)-variation(w))/(z-w);
            continue;
          }
        }
        const auto a = nearby_node(one,{},z), c = nearby_node(one,{},w);
        if (a && w == *a) sum += deflated(one,{},*a,z);
        else if (c && z == *c) sum += deflated(one,{},*c,w);
        else if (a && a == c)
          sum += ((z-*a)*deflated(one,{},*a,z)-(w-*a)*deflated(one,{},*a,w))/(z-w);
        else {
          const auto band = Spectrum::from_bands({b});
          sum += (band(z)-band(w))/(z-w);
        }
      }
    }
  }
  return sum.value();
}

} // namespace detail
} // namespace zeleno
