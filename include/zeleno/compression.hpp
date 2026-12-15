// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "dyson.hpp"

namespace zeleno {

struct Compression {
  Spectrum spectrum;
  std::vector<double> bounds;
  double occupation_bound;
};

// Bound the remainder after the constant and linear terms about each
// centroid. Keep the (normally tiny) linear term for a rounded centroid.
inline Compression compress(const Spectrum &s, std::span<const Complex> mesh, double atol,
                            std::optional<double> temperature = {}, size_t max_poles = 100000,
                            bool preserve_poles = true) {
  detail::positive_measure(s);
  detail::require(atol > 0 && std::isfinite(atol) && max_poles && (!mesh.empty() || temperature),
                  "Specify a positive compression tolerance, pole budget and target");
  if (temperature) detail::require(*temperature > 0 && std::isfinite(*temperature),"Expected positive temperature");
  for (auto z : mesh) detail::require(detail::finite(z) && z.imag() != 0.,"Expected off-axis compression points");
  struct Cell {
    double l, r;
    size_t first, end;
    bool discrete;
    Pole pole;
    std::vector<double> error;
    double worst;
    bool operator<(const Cell &other) const { return worst < other.worst; }
  };
  const auto levels = s.only_poles().merge_poles().poles();
  std::vector<Pole> lines;
  if (preserve_poles) lines = levels;
  std::priority_queue<Cell> cells;
  std::vector<detail::Sum> total(mesh.size()+1);
  std::vector<std::vector<Complex>> slopes;
  for (const auto &b : s.bands()) slopes.push_back(detail::slopes(b.grid,b.density,b.interpolation));
  auto accumulate = [&](const Cell &c, double sign) {
    for (size_t j = 0; j < total.size(); ++j) total[j] += sign*c.error[j];
  };
  auto add = [&](double l, double r, size_t first, size_t end) {
    const bool discrete = end > first;
    auto moment = [&](unsigned k, double center) {
      detail::Sum sum;
      if (discrete) {
        for (size_t j = first; j < end; ++j)
          sum += levels[j].weight*std::pow(levels[j].energy-center,int(k));
      } else for (size_t i = 0; i < s.bands().size(); ++i) {
        const auto &b = s.bands()[i];
        const double a = std::max(l,b.window.first), u = std::min(r,b.window.second);
        if (a >= u) continue;
        const auto &x = b.grid;
        for (size_t j = std::upper_bound(x.begin(),x.end(),a)-x.begin(); j < x.size() && x[j-1] < u; ++j) {
          const auto p = detail::piece(b,slopes[i],j,std::max(a,x[j-1]),std::min(u,x[j]));
          sum += detail::band_moment(b,p,k,1.,center);
        }
      }
      return sum.value().real();
    };
    const double m = std::midpoint(l,r), w = moment(0,m);
    detail::require(w > 0,"Unresolved mass in compression cell");
    const double e = std::clamp(m+moment(1,m)/w,l,r);
    const double first_error = std::abs(moment(1,e)), v = moment(2,e);
    detail::require(v >= 0,"Unresolved variance in compression cell");
    Cell c{l,r,first,end,discrete,{e,w},std::vector<double>(total.size()),0.};
    for (size_t j = 0; j < mesh.size(); ++j) {
      const auto z = mesh[j];
      const double d = std::abs(z-e), near = std::abs(z-std::clamp(z.real(),l,r));
      c.error[j] = (first_error+v/near)/d/d;
    }
    if (temperature) {
      const double t = *temperature;
      // |f'| <= 1/(4T), |f''| <= 1/(6 sqrt(3) T^2).
      c.error.back() = (.25*first_error+v/t/(12*std::sqrt(3.)))/t;
    }
    c.worst = *std::max_element(c.error.begin(),c.error.end());
    accumulate(c,1.);
    if (c.worst) cells.push(std::move(c));
    else lines.push_back(c.pole);
  };
  for (auto [l,r] : s.continuum_support()) add(l,r,0,0);
  if (!preserve_poles && !levels.empty()) add(levels.front().energy,levels.back().energy,0,levels.size());
  for (;;) {
    if (lines.size()+cells.size() > max_poles) throw std::runtime_error("Compression exceeded max_poles");
    if (std::ranges::all_of(total,[&](const auto &v) { return v.value().real() <= atol; })) break;
    if (cells.empty()) throw std::runtime_error("Unresolved compression bound");
    const auto c = cells.top();
    cells.pop();
    accumulate(c,-1.);
    if (c.discrete) {
      const size_t j = std::midpoint(c.first,c.end);
      add(c.l,levels[j-1].energy,c.first,j);
      add(levels[j].energy,c.r,j,c.end);
    } else {
      const double m = std::midpoint(c.l,c.r);
      if (!(c.l < m && m < c.r)) throw std::runtime_error("Compression reached the energy resolution");
      add(c.l,m,0,0);
      add(m,c.r,0,0);
    }
  }
  std::vector<detail::Sum> final(total.size());
  while (!cells.empty()) {
    const auto &c = cells.top();
    for (size_t j = 0; j < final.size(); ++j) final[j] += c.error[j];
    lines.push_back(c.pole);
    cells.pop();
  }
  Compression result{Spectrum::from_poles(std::move(lines)).merge_poles(),{},final.back().value().real()};
  for (size_t j = 0; j < mesh.size(); ++j) result.bounds.push_back(final[j].value().real());
  return result;
}

} // namespace zeleno
