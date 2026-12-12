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

inline std::optional<Pole> gap_pole(const Spectrum &s, std::span<const Complex> slopes, std::span<const Pole> levels,
                                    double mass, double lower, double upper) {
  require(lower < upper && std::isfinite(upper-lower), "Invalid spectral gap bounds");
  const auto &x = s.grid();
  const auto &y = s.density();
  for (const auto &p : levels)
    require(p.energy <= lower || p.energy >= upper, "Discrete weight inside the gap");
  for (size_t j = 1; j < x.size(); ++j)
    require((y[j-1] == 0. && y[j] == 0.) || x[j] <= lower || x[j-1] >= upper, "Continuum inside the gap");

  // Recover the rounding error in edge+offset (FastTwoSum). Subtract
  // nearby energies first, then restore this low part for a weak residue.
  const auto evaluate = [&](double edge, double offset) -> GapValue {
    const double energy = edge+offset;
    const double low = std::abs(edge) >= std::abs(offset) ? (edge-energy)+offset : (offset-energy)+edge;
    const auto distance = [&](double e) { return (energy-e)+low; };
    Sum g, slope;
    double scale = 0;
    bool band_edge = false;
    for (const auto &p : levels) {
      const double d = distance(p.energy);
      if (d == 0.) return {std::copysign(std::numeric_limits<double>::infinity(),edge == lower ? 1. : -1.),0.};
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
      const double d = left ? distance(x[j]) : -distance(x[j-1]);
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
    if (offset == 0. && (band_edge || value != 0.) &&
        std::abs(value) <= 32*std::numeric_limits<double>::epsilon()*scale)
      throw std::runtime_error("Unresolved Green function sign at a gap boundary");
    return {value,offset == 0. ? 0. : slope.value().real()};
  };

  // Strictly decreasing in the open gap. A zero at a band edge is
  // not an isolated pole. Use the one-sided limits even at point masses.
  if (evaluate(lower,0.).g <= 0 || evaluate(upper,0.).g >= 0) return {};
  const double half = (upper-lower)/2;
  auto v = evaluate(lower,half);
  const double edge = v.g > 0 ? upper : lower;
  double lo = v.g > 0 ? -half : 0., hi = v.g > 0 ? 0. : half;
  double offset = v.g > 0 ? -half : half;
  while (v.g != 0.) {
    const double mid = std::midpoint(lo,hi);
    if (mid == lo || mid == hi) break;
    offset = mid;
    v = evaluate(edge,offset);
    if (v.g > 0) lo = mid;
    else hi = mid;
  }
  const double energy = edge+offset, weight = mass/v.minus_derivative;
  if (!(energy > lower && energy < upper && weight > 0 && std::isfinite(weight)))
    throw std::runtime_error("Bath pole unresolved at double precision");
  return Pole{energy,weight};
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
  std::sort(support.begin(),support.end());
  std::vector<Pole> result;
  double end = support.front().second;
  for (const auto &[a,b] : support) {
    if (end < a) {
      if (const auto pole = detail::gap_pole(spectrum,d,levels,mass,end,a)) result.push_back(*pole);
    }
    end = std::max(end,b);
  }
  return result;
}

} // namespace zeleno
