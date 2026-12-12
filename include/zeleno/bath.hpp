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

inline std::optional<Pole> gap_pole(const Spectrum &s, std::span<const Complex> slopes, std::span<const Pole> levels,
                                    double mass, double lower, double upper) {
  require(lower < upper && std::isfinite(upper-lower), "Invalid spectral gap bounds");
  const auto &x = s.grid();
  const auto &y = s.density();
  for (const auto &p : levels)
    require(p.energy <= lower || p.energy >= upper, "Discrete weight inside the gap");
  for (size_t j = 1; j < x.size(); ++j)
    require((y[j-1] == 0. && y[j] == 0.) || x[j] <= lower || x[j-1] >= upper, "Continuum inside the gap");

  const auto evaluate = [&](GapPoint point, bool boundary = false) -> GapValue {
    Sum g, slope;
    double scale = 0;
    bool band_edge = false;
    for (const auto &p : levels) {
      const double d = point.distance(p.energy);
      if (d == 0.) return {std::copysign(std::numeric_limits<double>::infinity(),p.energy == lower ? 1. : -1.),0.};
      const double term = p.weight.real()/d;
      scale += std::abs(term);
      g += term;
      slope += term/d;
    }
    for (size_t j = 1; j < x.size(); ++j) {
      if (y[j-1] == 0. && y[j] == 0.) continue;
      const double h = x[j]-x[j-1];
      const auto c = shape(slopes,j,h,y[j]-y[j-1]);
      const bool left = x[j] <= lower;
      const double d = left ? point.distance(x[j]) : -point.distance(x[j-1]);
      const auto panel = left
        ? gap_panel(d,h,y[j].real(),y[j-1].real(),c.r.real(),c.l.real())
        : gap_panel(d,h,y[j-1].real(),y[j].real(),c.l.real(),c.r.real());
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
  const auto d = detail::slopes(spectrum.grid(),spectrum.density(),spectrum.interpolation());
  return detail::gap_pole(spectrum,d,detail::gap_levels(spectrum),mass,lower,upper);
}

// Merge touching support intervals, including coincident atoms and atoms
// embedded in a band. A single vanishing knot does not split a band.
inline std::vector<Pole> bath_poles(const Spectrum &spectrum, double normalization_tolerance = 1e-10) {
  const double mass = detail::dos_mass(spectrum,normalization_tolerance);
  const auto &x = spectrum.grid();
  const auto &y = spectrum.density();
  const auto d = detail::slopes(x,y,spectrum.interpolation());
  const auto levels = detail::gap_levels(spectrum);
  std::vector<std::pair<double,double>> support;
  for (size_t j = 1; j < x.size(); ++j)
    if (y[j-1] != 0. || y[j] != 0.) support.emplace_back(x[j-1],x[j]);
  for (const auto &p : levels) support.emplace_back(p.energy,p.energy);
  std::vector<Pole> result;
  detail::each_gap(std::move(support),[&](double lower, double upper) {
    if (const auto pole = detail::gap_pole(spectrum,d,levels,mass,lower,upper)) result.push_back(*pole);
  });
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
