// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "gf.hpp"

namespace zeleno {

inline double gf_distance(const GF &a, const GF &b, std::span<const Complex> mesh) {
  detail::require(!mesh.empty(),"Empty comparison mesh");
  double result = 0;
  for (auto z : mesh) result = std::max(result,std::abs(detail::checked(a(z)-b(z))));
  return result;
}

inline double moment_distance(const Spectrum &a, const Spectrum &b, unsigned orders = 4,
                              double scale = 1., double origin = 0.) {
  detail::require(orders && orders <= 33 && scale > 0 && std::isfinite(scale) && std::isfinite(origin),
                  "Invalid moment comparison");
  double result = 0;
  for (unsigned j = 0; j < orders; ++j) {
    const auto delta = a.scaled_moment(j,scale,origin)-b.scaled_moment(j,scale,origin);
    result = std::max(result,std::abs(detail::checked(delta)));
  }
  return result;
}

// Sweep the jump locations and panel boundaries once. On each interval
// only active panels contribute to changes of the cumulative weights.
inline double wasserstein_distance(const Spectrum &a, const Spectrum &b, double atol = 1e-10,
                                   double mass_tolerance = 1e-10) {
  detail::require(atol > 0 && std::isfinite(atol),"Invalid distance tolerance");
  const double ma = detail::dos_mass(a,mass_tolerance), mb = detail::dos_mass(b,mass_tolerance);
  struct Panel {
    const Band *band;
    detail::Piece piece;
    double factor;
  };
  std::vector<Panel> panels, active;
  std::vector<Pole> jumps;
  std::vector<double> x;
  auto add = [&](const Spectrum &s, double factor) {
    for (auto p : s.poles()) {
      x.push_back(p.energy);
      jumps.push_back({p.energy,factor*p.weight});
    }
    for (const auto &band : s.bands()) {
      const auto d = detail::slopes(band.grid,band.density,band.interpolation);
      band.panels([&](size_t j, double l, double r) {
        x.push_back(l);
        x.push_back(r);
        panels.push_back({&band,detail::piece(band,d,j,l,r),factor});
      });
    }
  };
  add(a,1/ma);
  add(b,-1/mb);
  detail::unique_grid(x);
  std::sort(jumps.begin(),jumps.end(),[](auto p, auto q) { return p.energy < q.energy; });
  std::sort(panels.begin(),panels.end(),[](auto &p, auto &q) { return p.piece.a < q.piece.a; });
  size_t jump = 0, panel = 0;
  detail::Sum cdf, area;
  for (size_t j = 1; j < x.size(); ++j) {
    const double l = x[j-1], r = x[j], width = r-l;
    while (jump < jumps.size() && jumps[jump].energy == l) cdf += jumps[jump++].weight;
    std::erase_if(active,[&](const Panel &p) { return p.piece.b <= l; });
    while (panel < panels.size() && panels[panel].piece.a == l) active.push_back(panels[panel++]);
    if (active.empty()) {
      area += width*std::abs(cdf.value());
      continue;
    }
    // Clip once and work in displacement from l: rounding an interior
    // coordinate to l+u loses the CDF variation in a far-displaced band.
    struct Local {
      Band band;
      detail::Piece piece;
      double factor;
    };
    std::vector<Local> local;
    for (const auto &p : active) {
      const auto &b = *p.band;
      auto q = p.piece.clip(l,r);
      q.a = 0.;
      q.b = width;
      local.push_back({Band({b.grid.front()-l,b.grid.back()-l},{1.,1.},b.left_power,b.right_power,
                            Interpolation::linear,{},b.left_log,b.right_log),q,p.factor});
    }
    auto mass = [&](double u) {
      detail::Sum sum;
      if (u > 0) for (const auto &p : local)
        sum += p.factor*detail::band_moment(p.band,p.piece.clip(0.,u),0,1.,0.);
      return sum.value();
    };
    // A quartic coordinate at either edge regularizes even a very slow
    // power-law onset of the CDF. Split the absolute value at all jumps.
    for (bool right : {false,true}) {
      area += detail::integrate([&](double u) -> Complex {
        const double t = .5*u*u*u*u;
        const double offset = right ? width-width*t : width*t;
        return (2*width*u*u*u)*std::abs(cdf.value()+mass(offset));
      },0.,1.,atol/(2*x.size()),52);
    }
    cdf += mass(width);
  }
  return area.value().real();
}

} // namespace zeleno
