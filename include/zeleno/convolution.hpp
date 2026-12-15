// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"

namespace zeleno {
namespace detail {

// Keep disconnected portions separate, including holes in a single table.
struct Segment {
  const Band &band;
  std::vector<Piece> pieces;
  double start() const { return pieces.front().a; }
  double end() const { return pieces.back().b; }
};

inline std::vector<Segment> segments(const Spectrum &s) {
  std::vector<Segment> out;
  for (const auto &b : s.bands()) {
    const auto d = slopes(b.grid,b.density,b.interpolation);
    b.panels([&](size_t j, double l, double r) {
      if (b.density[j-1] == 0. && b.density[j] == 0.) return;
      if (out.empty() || &out.back().band != &b || out.back().end() != l) out.push_back({b,{}});
      out.back().pieces.push_back(piece(b,d,j,l,r));
    });
  }
  return out;
}

// Smooth leading coefficient and effective power at a panel end.
struct Onset {
  Complex coefficient;
  double power;
  unsigned log;
};

inline Onset onset(const Band &b, const Piece &p, bool left) {
  require(!b.marginal(),"Marginal inverse logarithms require separate continuum convolution");
  const double e = left ? p.a : p.b;
  const auto v = left ? p.l : p.r;
  if (v == 0.) return {0.,1+(e == (left ? b.grid.front() : b.grid.back()) ? b.onset(left) : 0.),0};
  if (e != (left ? b.grid.front() : b.grid.back())) return {v*edge_factor(b,e),0,0};
  const double width = b.grid.back()-b.grid.front();
  return {v*std::pow(width,left ? b.right_power-b.right_log : b.left_power-b.left_log),
          b.onset(left),unsigned(left ? b.left_log : b.right_log)};
}

// Evaluate the panel with specified endpoint powers divided out. Distances
// are local, so a rounded E = edge never evaluates a divergent factor.
inline Complex reduced_panel(const Band &b, const Piece &p, double l, double r, bool left, bool right) {
  const double width = p.b-p.a, t = l/width, v = r/width;
  const bool zl = left && p.l == 0., zr = right && p.r == 0.;
  Complex value = p.at(t,v);
  if (zl || zr) {
    const Complex correction = v*p.s.l+t*p.s.r;
    if (zl && zr) value = correction/width/width;
    else value = (zl ? p.r+v*correction : p.l+t*correction)/width;
  }
  auto side = [&](double d, double other, double power, unsigned logs, bool divide) {
    // log(W/other) vanishes linearly in d.
    double f = divide ? 1. : std::pow(d,power);
    if (logs) {
      const double v = divide && d < resolution*other ? 1/other :
                       edge_log(other,d)/(divide ? d : 1.);
      f *= logs == 1 ? v : v*v;
    }
    return f;
  };
  const double a = (p.a-b.grid.front())+l, c = (b.grid.back()-p.b)+r;
  return value*side(a,c,b.left_power,b.right_log,left && p.a == b.grid.front())*
               side(c,a,b.right_power,b.left_log,right && p.b == b.grid.back());
}

inline Complex overlap(const Segment &a, const Segment &b, const Piece &p, const Piece &q, double w) {
  const double dx = p.b-p.a, dy = q.b-q.a;
  const double h = std::min({w-(p.a+q.a),(p.b+q.b)-w,dx,dy});
  if (h <= 0.) return 0.;
  const double low = w-(p.a+q.b), high = (p.b+q.a)-w;
  const double l1 = std::max(0.,low), r1 = std::max(0.,high);
  const double l2 = std::max(0.,-high), r2 = std::max(0.,-low);
  if (a.band.regular() && b.band.regular()) {
    // The product of two cubics has degree at most six.
    auto product = [&](double t) {
      const double u = h*t, v = h*(1-t);
      return p.at((l1+u)/dx,(r1+v)/dx)*q.at((l2+v)/dy,(r2+u)/dy);
    };
    auto pair = [&](double x) { return product(.5-.5*x)+product(.5+.5*x); };
    return h*(.17392742256872693*pair(.8611363115940526)+.32607257743127307*pair(.3399810435848563));
  }
  const double alpha = (l1 ? 0 : onset(a.band,p,true).power)+(r2 ? 0 : onset(b.band,q,false).power);
  const double beta = (r1 ? 0 : onset(a.band,p,false).power)+(l2 ? 0 : onset(b.band,q,true).power);
  const Band weight({0.,h},{1.,1.},alpha,beta);
  return edge_integral(weight,0.,h,[&](double u, double v, double jac, double) {
    if (!jac) return Complex{};
    return jac*reduced_panel(a.band,p,l1+u,r1+v,!l1,!r1)*
               reduced_panel(b.band,q,l2+v,r2+u,!l2,!r2);
  });
}

inline Complex convolution_density(const Segment &a, const Segment &b, double w) {
  Sum sum;
  size_t i = 0, j = b.pieces.size();
  while (i < a.pieces.size() && j) {
    const auto &p = a.pieces[i], &q = b.pieces[j-1];
    sum += overlap(a,b,p,q,w);
    if (p.b+q.a <= w) ++i;
    if (p.b+q.a >= w) --j;
  }
  return sum.value();
}

// At an outer threshold the overlap shrinks to zero. At an inner
// threshold opposite edges meet. Their product gives a logarithm if
// p+q=-1 and a power |w-w0|^(1+p+q) for p+q<-1.
struct Threshold {
  double energy, power;
  unsigned log;
  Complex left, right;
};

inline std::vector<Band> convolve_segments(const Segment &a, const Segment &b,
                                          std::span<const double> grid, Accuracy tol) {
  std::vector<Threshold> thresholds;
  std::vector<double> knots;
  const auto beta = [](double x, double y) {
    return std::exp(std::lgamma(x)+std::lgamma(y)-std::lgamma(x+y));
  };
  for (bool l : {true,false}) for (bool r : {true,false}) {
    const double e = (l ? a.start() : a.end())+(r ? b.start() : b.end());
    knots.push_back(e);
    auto x = onset(a.band,l ? a.pieces.front() : a.pieces.back(),l);
    auto y = onset(b.band,r ? b.pieces.front() : b.pieces.back(),r);
    const double power = 1+(x.power+y.power);
    if (power > 0) continue;
    require(!x.log && !y.log,"Unresolved logarithmic convolution threshold");
    const Complex c = x.coefficient*y.coefficient;
    if (l == r) {
      const Complex end = c*beta(1+x.power,1+y.power);
      thresholds.push_back({e,power,0,end,end});
    } else {
      if (!l) std::swap(x,y);
      if (!power) thresholds.push_back({e,0,1,c,c});
      else thresholds.push_back({e,power,0,c*beta(1+x.power,-power),c*beta(1+y.power,-power)});
    }
  }
  const double lo = a.start()+b.start(), hi = a.end()+b.end();
  require(lo < hi && std::isfinite(hi-lo),"Unresolved convolution support");
  // Seed the sums of knots, including internal corners of the interpolants.
  for (const auto &p : a.pieces) {
    knots.push_back(p.a+b.end());
    if (a.pieces.size() <= tol.limit/b.pieces.size()) {
      for (const auto &q : b.pieces) knots.push_back(p.a+q.a);
    } else knots.push_back(p.a+b.start());
  }
  for (const auto &q : b.pieces) {
    knots.push_back(a.start()+q.a);
    knots.push_back(a.end()+q.a);
  }
  for (double e : grid) if (lo < e && e < hi) knots.push_back(e);
  unique_grid(knots);
  std::vector<double> boundaries{lo,hi};
  for (const auto &t : thresholds) if (lo < t.energy && t.energy < hi) boundaries.push_back(t.energy);
  unique_grid(boundaries);
  std::vector<Band> result;
  for (size_t j = 1; j < boundaries.size(); ++j) {
    const double l = boundaries[j-1], r = boundaries[j];
    Threshold lower{l,0,0,{},{}}, upper{r,0,0,{},{}};
    // Both opposite corners can coincide, e.g. for two arcsine laws.
    // Add equally singular leading terms before interpolating the rest.
    auto combine = [](Threshold &edge, const Threshold &t) {
      if (t.power < edge.power || (t.power == edge.power && t.log > edge.log)) edge = t;
      else if (t.power == edge.power && t.log == edge.log) {
        edge.left += t.left;
        edge.right += t.right;
      }
    };
    for (const auto &t : thresholds) {
      if (l == t.energy) combine(lower,t);
      if (r == t.energy) combine(upper,t);
    }
    // Extend the *inactive* end of a logarithm to keep its zero outside
    // the integration window. Split if both ends require a logarithm.
    auto build = [&](double start, double end, Threshold left, Threshold right) {
      const double width = end-start;
      const double first = start-(right.log ? width : 0.), last = end+(left.log ? width : 0.);
      const Band factor({first,last},{1.,1.},left.power,right.power,Interpolation::linear,
                        Interval{start,end},left.log,right.log);
      std::vector<double> seeds{start,end};
      for (double e : knots) if (start < e && e < end) seeds.push_back(e);
      unique_grid(seeds);
      auto [x,y] = tabulate(seeds,[&](double e) -> Complex {
        if (e == start && (left.power || left.log))
          return left.right/std::pow(last-start,right.power);
        if (e == end && (right.power || right.log))
          return right.left/std::pow(end-first,left.power);
        // A finite outer step still carries the other end's factor, e.g.
        // log(2) for the self-convolution of an arcsine density.
        if (e == lo) return left.right/edge_factor(factor,e);
        if (e == hi) return right.left/edge_factor(factor,e);
        return convolution_density(a,b,e)/edge_factor(factor,e);
      },tol,true);
      result.push_back(replace_table(factor,std::move(x),std::move(y)));
    };
    if ((lower.log && (upper.log || upper.power)) || (upper.log && lower.power)) {
      const double mid = std::midpoint(l,r);
      build(l,mid,lower,{mid,0,0,{},{}});
      build(mid,r,{mid,0,0,{},{}},upper);
    } else build(l,r,lower,upper);
  }
  return result;
}
} // namespace detail

inline Spectrum convolve(const Spectrum &a, const Spectrum &b, std::span<const double> grid = {},
                         double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  const detail::Accuracy tol(atol,rtol,max_points);
  if (!grid.empty()) detail::check_grid(grid);
  std::vector<Band> bands;
  std::vector<Pole> lines;
  for (auto p : a.poles()) for (auto q : b.poles())
    if (p.weight != 0. && q.weight != 0.) lines.push_back({p.energy+q.energy,p.weight*q.weight});
  auto translate = [&](const Spectrum &s, const Spectrum &t) {
    const auto c = t.without_poles();
    for (auto p : s.poles()) if (p.weight != 0.) {
      const auto shift = p.weight*c.shifted(p.energy);
      for (const auto &band : shift.bands()) bands.push_back(band);
    }
  };
  translate(a,b);
  translate(b,a);
  const auto left = detail::segments(a), right = detail::segments(b);
  for (const auto &p : left) for (const auto &q : right)
    for (auto &band : detail::convolve_segments(p,q,grid,tol)) bands.push_back(std::move(band));
  return Spectrum::from_bands(std::move(bands),std::move(lines)).merge_poles();
}

} // namespace zeleno
