// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "dyson.hpp"
#include <optional>

namespace zeleno {

namespace detail {
struct GapValue {
  double g, minus_derivative;
};

// Orient t in [0,1] away from the evaluation point: |x-E| = d+h*t.
// Integrate A/|x-E| and A/(x-E)^2 together. Only G is needed at an edge.
inline GapValue gap_panel(double d, double h, double a, double b, double l, double r) {
  if (d > h) {
    // Expand in q*(1-t), q < 1/2. Integrate each power against the
    // interpolant exactly; differentiation brings down a factor k+1.
    const double q = h/(d+h);
    double g = 0, slope = 0, power = q;
    for (int k = 0; k < 64; ++k) {
      const double n = k+1;
      const double moment = (n*a+b+n*((n+1)*l+2*r)/((n+2)*(n+3)))/(n*(n+1));
      g += power*moment;
      slope += n*power*moment;
      power *= q;
      if (power < q*1e-19) break;
    }
    return {g,slope/(d+h)};
  }
  // J_n = integral t^n/(u+t) dt, u=d/h. Integration by parts gives
  // integral t^n/(u+t)^2 dt = n*J_(n-1) - 1/(1+u) for n >= 1.
  const double c1 = b-a+l, c2 = r-2*l, c3 = l-r;
  if (d == 0) return {a > 0 ? std::numeric_limits<double>::infinity() : c1+c2/2+c3/3,0.};
  const double u = d/h, end = 1/(1+u);
  const double j0 = std::log1p(u)-std::log(u);
  const double j1 = 1-u*j0, j2 = 0.5-u*j1, j3 = 1./3-u*j2;
  const double slope = c1*(j0-end)+c2*(2*j1-end)+c3*(3*j2-end);
  return {a*j0+c1*j1+c2*j2+c3*j3,(a/d)*end+slope/h};
}

// Combine coincident levels before division. Splitting one weight into
// several terms can otherwise change the sign at a zero on a gap boundary.
inline std::vector<Pole> gap_levels(const Spectrum &s) {
  std::vector<Pole> levels;
  for (const auto &p : s.poles()) if (p.weight != 0.) levels.push_back(p);
  std::sort(levels.begin(),levels.end(),[](const Pole &a, const Pole &b) { return a.energy < b.energy; });
  size_t count = 0;
  for (size_t j = 0; j < levels.size();) {
    const double energy = levels[j].energy;
    Sum weight;
    do { weight += levels[j++].weight; } while (j < levels.size() && levels[j].energy == energy);
    levels[count++] = {energy,weight.value()};
  }
  levels.resize(count);
  return levels;
}

// Subtract nearby energies first, then restore the rounding error in
// edge+offset (FastTwoSum). The low part can matter for a weak residue.
struct GapPoint {
  double energy, low;
  GapPoint(double edge, double offset = 0.) : energy(edge+offset),
    low(std::abs(edge) >= std::abs(offset) ? (edge-energy)+offset : (offset-energy)+edge) {}
  double distance(double e) const { return (energy-e)+low; }
};

// For a decreasing function with a strict sign change. Bisect in the
// displacement from the nearer endpoint, down to adjacent doubles.
template<class F>
GapPoint gap_zero(double lower, double upper, const F &value) {
  // Use zero itself as an anchor when the gap straddles the Fermi level.
  // Otherwise the last bit of an endpoint sets the resolution near zero.
  if (lower < 0 && upper > 0) {
    const double center = value(GapPoint(0.));
    if (center == 0.) return GapPoint(0.);
    if (center > 0) lower = 0.;
    else upper = 0.;
  }
  const double half = (upper-lower)/2;
  GapPoint point(lower,half);
  double v = value(point);
  const double edge = v > 0 ? upper : lower;
  double lo = v > 0 ? -half : 0., hi = v > 0 ? 0. : half;
  while (v != 0.) {
    const double mid = std::midpoint(lo,hi);
    if (mid == lo || mid == hi) break;
    point = GapPoint(edge,mid);
    v = value(point);
    // Once the rounded midpoint coincides with the edge and the root
    // is still closer, no representable interior energy exists. Continuing
    // to halve d can overflow the slope before we diagnose this situation.
    if ((point.energy == lower && v <= 0.) || (point.energy == upper && v >= 0.)) break;
    if (v > 0) lo = mid;
    else hi = mid;
  }
  if (!(point.energy > lower && point.energy < upper))
    throw std::runtime_error("Bath pole unresolved at double precision");
  return point;
}

template<class F>
void each_gap(std::vector<std::pair<double,double>> support, const F &visit) {
  if (support.empty()) return;
  std::sort(support.begin(),support.end());
  double end = support.front().second;
  for (const auto &[a,b] : support) {
    if (end < a) visit(end,a);
    end = std::max(end,b);
  }
}

template<class B>
GapValue band_gap_panel(const B &band, double lo, double hi, bool left, double d,
                        double near, double far, double l, double r, bool boundary) {
  const double h = hi-lo;
  if (band.regular()) return gap_panel(d,h,near,far,l,r);
  const double power = left ? (hi == band.grid.back() ? band.onset(false) : 0.)
                            : (lo == band.grid.front() ? band.onset(true) : 0.);
  if (d == 0 && near > 0 && power <= 0) return {std::numeric_limits<double>::infinity(),0.};
  const bool soft = d == 0 && near > 0;
  const auto v = edge_integral(band,lo,hi,[&](double u, double v, double weight, double) {
    const double a = left ? v : u, b = left ? u : v;
    const double t = a/h, w = b/h;
    if (d == 0 && !soft) return Complex(weight*(far+w*(w*l+t*r))/h);
    const double y = w*near+t*far+t*w*(w*l+t*r);
    if (y == 0.) return Complex{};
    const double g = soft ? weight*y : weight*y/(d+a);
    return Complex(g,boundary ? 0. : g/(d+a));
  },0.,soft && !left,soft && left,d);
  return {v.real(),v.imag()};
}

inline std::optional<Pole> gap_pole(const Spectrum &s, std::span<const Pole> levels,
                                    double mass, double lower, double upper, std::optional<double> level = {}) {
  require(lower < upper && std::isfinite(upper-lower), "Invalid spectral gap bounds");
  for (const auto &p : levels)
    require(p.energy <= lower || p.energy >= upper, "Discrete weight inside the gap");
  struct Panel { const Band *band; Piece piece; };
  std::vector<Panel> panels;
  for (const auto &b : s.bands()) {
    const auto d = slopes(b.grid,b.density,b.interpolation);
    b.panels([&](size_t j, double a, double c) {
      if (b.density[j-1] == 0. && b.density[j] == 0.) return;
      require(c <= lower || a >= upper, "Continuum inside the gap");
      panels.push_back({&b,piece(b,d,j,a,c)});
    });
  }

  const auto evaluate = [&](GapPoint point, bool boundary = false) -> GapValue {
    Sum g, slope;
    double scale = 0;
    bool band_edge = false;
    if (level) {
      // -G^{-1} = level - x + Delta(x) + Sigma(x) decreases in a gap.
      g += -point.distance(*level);
      slope += 1.;
      scale = std::abs(point.distance(*level));
    }
    for (const auto &p : levels) {
      const double d = point.distance(p.energy);
      if (d == 0.) return {std::copysign(std::numeric_limits<double>::infinity(),p.energy == lower ? 1. : -1.),0.};
      const double term = p.weight.real()/d;
      scale += std::abs(term);
      g += term;
      slope += term/d;
    }
    for (const auto &[band,p] : panels) {
      const bool left = p.b <= lower;
      const double d = left ? point.distance(p.b) : -point.distance(p.a);
      const auto panel = band_gap_panel(*band,p.a,p.b,left,d,(left ? p.r : p.l).real(),(left ? p.l : p.r).real(),
                                        (left ? p.s.r : p.s.l).real(),(left ? p.s.l : p.s.r).real(),boundary);
      const double term = left ? panel.g : -panel.g;
      if (d == 0. && std::isinf(term)) return {term,0.};
      band_edge |= d == 0.;
      scale += panel.g;
      g += term;
      slope += panel.minus_derivative;
    }
    const double value = g.value().real();
    // At a soft edge a rounding error in G can create an apparent pole
    // with finite weight. Require a resolved sign, even for a computed zero.
    if (boundary && (band_edge || value != 0.) &&
        std::abs(value) <= 32*std::numeric_limits<double>::epsilon()*scale)
      throw std::runtime_error("Unresolved Green function sign at a gap boundary");
    return {value,boundary ? 0. : slope.value().real()};
  };

  // Strictly decreasing in the open gap. A zero at a band edge is
  // not an isolated pole. Use the one-sided limits even at point masses.
  if (evaluate(lower,true).g <= 0 || evaluate(upper,true).g >= 0) return {};
  const auto point = gap_zero(lower,upper,[&](GapPoint p) { return evaluate(p).g; });
  const double weight = mass/evaluate(point).minus_derivative;
  if (!(weight > 0 && std::isfinite(weight)))
    throw std::runtime_error("Bath pole unresolved at double precision");
  return Pole{point.energy,weight};
}
} // namespace detail

// Pole of -1/G in a specified open gap, for G normalized to unit mass.
inline std::optional<Pole> bath_pole(const Spectrum &spectrum, double lower, double upper,
                                     double normalization_tolerance = 1e-10) {
  const double mass = detail::dos_mass(spectrum,normalization_tolerance);
  return detail::gap_pole(spectrum,detail::gap_levels(spectrum),mass,lower,upper);
}

// Merge touching support intervals, including coincident atoms and atoms
// embedded in a band. A single vanishing knot does not split a band.
inline std::vector<Pole> bath_poles(const Spectrum &spectrum, double normalization_tolerance = 1e-10) {
  const double mass = detail::dos_mass(spectrum,normalization_tolerance);
  const auto levels = detail::gap_levels(spectrum);
  std::vector<Pole> result;
  detail::each_gap(spectrum.support(),[&](double lower, double upper) {
    if (const auto pole = detail::gap_pole(spectrum,levels,mass,lower,upper)) result.push_back(*pole);
  });
  return result;
}

// Dynamic parts are causal spectral measures; absorb all real static
// terms into level. Interior poles partition the requested continuum gap.
inline std::vector<Pole> bound_states(double level, const Spectrum &hybridization, double lower, double upper,
                                      const Spectrum &self_energy = Spectrum()) {
  detail::require(std::isfinite(level),"Nonfinite local energy");
  const auto s = hybridization+self_energy;
  detail::positive_measure(s);
  const auto levels = detail::gap_levels(s);
  std::vector<Pole> result;
  const auto search = [&](double right) {
    if (auto p = detail::gap_pole(s,levels,1.,lower,right,level)) result.push_back(*p);
    lower = right;
  };
  for (const auto &p : levels) if (lower < p.energy && p.energy < upper) search(p.energy);
  search(upper);
  return result;
}

enum class PoleStatus { resolved, cancelled, unresolved, inconsistent };

template<class P, class Weight>
struct PoleSeparation {
  P inverse;
  std::optional<P> self_energy;
  Weight difference;
  PoleStatus status;
  std::optional<P> bath;
};
using BathSeparation = PoleSeparation<Pole,double>;

namespace detail {
// Match in the physical frequency variable, never in the DOS argument.
// Each list contains one total residue per energy. Reject ambiguous matches
// in either direction rather than assigning a nearby level by proximity.
template<class P>
std::vector<const P *> match_poles(std::span<const P> inverse, std::span<const P> sigma,
                                   double tolerance, double resolution) {
  require(tolerance >= 0 && std::isfinite(tolerance) && resolution >= 0 && std::isfinite(resolution),
          "Invalid energy tolerance or residue resolution");
  std::vector<const P *> matches(inverse.size());
  for (size_t i = 0; i < inverse.size(); ++i)
    require(std::isfinite(inverse[i].energy) && (!i || inverse[i-1].energy < inverse[i].energy),
            "Inverse poles must have strictly increasing finite energies");
  for (const auto &p : sigma) {
    require(std::isfinite(p.energy), "Nonfinite self-energy pole");
    const auto it = std::lower_bound(inverse.begin(),inverse.end(),p.energy,
      [=](const P &q, double e) { return e-q.energy > tolerance; });
    require(it != inverse.end() && std::abs(it->energy-p.energy) <= tolerance, "Unmatched self-energy pole");
    auto &match = matches[it-inverse.begin()];
    require(!match && (it+1 == inverse.end() || (it+1)->energy-p.energy > tolerance),
            "Ambiguous pole match");
    match = &p;
  }
  return matches;
}

inline PoleStatus classify_residue(std::span<const double> eigenvalues, double roundoff, double resolution) {
  auto status = PoleStatus::cancelled;
  for (double w : eigenvalues) {
    if (std::abs(w) <= roundoff) continue;
    if (std::abs(w) <= resolution) status = PoleStatus::unresolved;
    else if (w < 0) return PoleStatus::inconsistent;
    else if (status == PoleStatus::cancelled) status = PoleStatus::resolved;
  }
  return status;
}
} // namespace detail

inline std::vector<BathSeparation> separate_bath_poles(std::span<const Pole> inverse,
    std::span<const Pole> self_energy, double energy_tolerance = 0, double resolution = 0) {
  const auto matches = detail::match_poles(inverse,self_energy,energy_tolerance,resolution);
  const auto weight = [](const Pole &p) {
    detail::require(detail::finite(p.weight) && p.weight.imag() == 0 && p.weight.real() > 0,
                    "Expected a positive real residue");
    return p.weight.real();
  };
  std::vector<BathSeparation> result;
  for (size_t i = 0; i < inverse.size(); ++i) {
    const double a = weight(inverse[i]), b = matches[i] ? weight(*matches[i]) : 0.;
    const double tol = 64*std::numeric_limits<double>::epsilon()*std::max(a,b);
    const double w = a-b;
    const auto status = detail::classify_residue({&w,1},tol,resolution);
    auto &row = result.emplace_back(BathSeparation{inverse[i],{},w,status,{}});
    if (matches[i]) row.self_energy = *matches[i];
    if (status == PoleStatus::resolved) row.bath = Pole{inverse[i].energy,w};
  }
  return result;
}

} // namespace zeleno
