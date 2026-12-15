// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "convolution.hpp"
#include "lehmann.hpp"

namespace zeleno {
namespace detail {

// Build the forward and reverse *correlations*, then use detailed balance
// on the dominant side. Subtracting them would lose small transfer weights.
inline LehmannResult pair_diagram(const Spectrum &a, const Spectrum &b, double temperature, bool ph,
                                 Accuracy tol) {
  const auto [p,q] = a.thermal_split(temperature,tol.atol,tol.rtol,tol.limit);
  const auto [u,v] = b.thermal_split(temperature,tol.atol,tol.rtol,tol.limit);
  Sum elastic;
  auto part = [&](const Spectrum &x, const Spectrum &y, double sign) {
    const auto c = convolve(x,y,{},tol.atol,tol.rtol,tol.limit);
    if (sign > 0) for (auto line : c.poles()) if (line.energy == 0) elastic += line.weight;
    const auto inf = std::numeric_limits<double>::infinity();
    const auto half = sign > 0 ? c.restrict(0,inf) : c.restrict(-inf,0);
    if (!temperature) {
      std::vector<Pole> poles;
      for (auto line : half.poles()) if (line.energy) poles.push_back(line);
      return sign*Spectrum::from_bands(half.bands(),std::move(poles));
    }
    const double cut = 32*std::min(temperature,std::numeric_limits<double>::max()/64);
    return half.reweight([&](double w) { return -sign*std::expm1(-std::abs(w)/temperature); },
                         {0.,sign*cut},tol.atol,tol.rtol,tol.limit);
  };
  const auto plus = part(ph ? p.reflected() : q,v,1.);
  const auto minus = part(ph ? q.reflected() : p,u,-1.);
  return {(plus+minus).merge_poles(),elastic.value()};
}

// Divide a commutator density by E before interpolation. At a simple
// polynomial zero use the exact one-sided quotient of the adjacent panel.
inline Spectrum bose_weight(const Spectrum &b, double t, double sign, Accuracy tol) {
  const auto kernel = [&](double e) {
    const double x = std::abs(e)/t;
    if (!e || !x) return t;
    return std::abs(e)*(sign*e < 0 ? std::exp(-x) : 1.)/(-std::expm1(-x));
  };
  std::vector<Pole> lines;
  for (auto p : b.poles()) if (p.weight != 0.) {
    require(p.energy != 0.,"Supply a bosonic zero mode as static_weight");
    p.weight *= kernel(p.energy)/p.energy;
    if (p.weight != 0.) lines.push_back(p);
  }
  std::vector<Band> bands;
  const double cut = 32*std::min(t,std::numeric_limits<double>::max()/64);
  for (const auto &band : b.bands()) {
    const auto d = slopes(band.grid,band.density,band.interpolation);
    for (bool positive : {false,true}) {
      Band factor = band;
      auto &[l,r] = factor.window;
      if (positive) l = std::max(l,0.);
      else r = std::min(r,0.);
      if (l >= r) continue;
      const auto &x = band.grid;
      const bool at_zero = l == 0 || r == 0;
      const bool power = at_zero && (positive ? x.front() == 0 && band.left_power > 0 :
                                                x.back() == 0 && band.right_power > 0);
      Complex slope = 0.;
      if (power) (positive ? factor.left_power : factor.right_power) -= 1.;
      else if (at_zero) {
        const auto it = std::lower_bound(x.begin(),x.end(),0.);
        require(it != x.end() && *it == 0 && band.density[it-x.begin()] == 0.,
                "Bose density needs a positive edge power or a zero knot at zero");
        const size_t j = it-x.begin()+positive;
        const auto p = piece(band,d,j,x[j-1],x[j]);
        slope = (p.r-p.l+(positive ? p.s.l : -p.s.r))/(p.b-p.a);
      }
      const std::array<double,2> cuts{-cut,cut};
      auto [grid,y] = tabulate(band_seeds(factor,cuts,true),[&](double e) {
        const Complex v = prefactor(band,d,e);
        return (power ? (positive ? v : -v) : e == 0. ? slope : v/e)*kernel(e);
      },tol);
      bands.push_back(replace_table(factor,std::move(grid),std::move(y)));
    }
  }
  return Spectrum::from_bands(std::move(bands),std::move(lines));
}
} // namespace detail

inline LehmannResult particle_hole(const Spectrum &a, const Spectrum &b, double temperature,
                                   double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  return detail::pair_diagram(a,b,temperature,true,{atol,rtol,max_points});
}

inline LehmannResult particle_pair(const Spectrum &a, const Spectrum &b, double temperature,
                                   double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  return detail::pair_diagram(a,b,temperature,false,{atol,rtol,max_points});
}

inline Spectrum second_order(const Spectrum &a, const Spectrum &b, const Spectrum &c, double interaction,
                             double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  detail::require(std::isfinite(interaction),"Invalid interaction");
  const auto [p,q] = a.thermal_split(temperature,atol,rtol,max_points);
  const auto [u,v] = b.thermal_split(temperature,atol,rtol,max_points);
  const auto [x,y] = c.thermal_split(temperature,atol,rtol,max_points);
  auto triple = [&](const Spectrum &f, const Spectrum &g, const Spectrum &h) {
    return convolve(convolve(f,g,{},atol,rtol,max_points),h.reflected(),{},atol,rtol,max_points);
  };
  return (interaction*interaction)*(triple(p,u,y)+triple(q,v,x)).merge_poles();
}

inline Spectrum fermion_boson(const Spectrum &a, const Spectrum &b, double temperature, Complex static_weight = 0.,
                              double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  const auto [p,q] = a.thermal_split(temperature,atol,rtol,max_points);
  auto weight = [&](double sign) {
    if (temperature) return detail::bose_weight(b,temperature,sign,{atol,rtol,max_points});
    for (auto line : b.poles()) detail::require(line.energy || line.weight == 0.,"Use static_weight for a zero mode");
    const double inf = std::numeric_limits<double>::infinity();
    return sign > 0 ? b.restrict(0,inf) : (-1.)*b.restrict(-inf,0);
  };
  auto result = convolve(q,weight(1.),{},atol,rtol,max_points)+convolve(p,weight(-1.),{},atol,rtol,max_points);
  if (static_weight != 0.) result = result+a*static_weight;
  return result.merge_poles();
}
} // namespace zeleno
