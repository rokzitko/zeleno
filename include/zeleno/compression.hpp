// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "dyson.hpp"

namespace zeleno {

struct Compression {
  Spectrum spectrum;
  std::vector<double> bounds;
  double occupation_bound;
};

namespace detail {
// m is a moment of (E-e)/unit. Combine its units with the resolvent
// distances before rounding: m*unit^2 alone may underflow or overflow.
inline double compression_term(double m, double unit, double d, int power, double distance = 1.) {
  if (!m) return 0.;
  require(std::isfinite(d) && std::isfinite(distance),"Unrepresentable compression distance");
  int a, b, c, f;
  const double ratio = std::frexp(unit,&a)/std::frexp(d,&b);
  const double v = std::frexp(m,&c)/std::frexp(distance,&f);
  return std::scalbn(v*(power == 1 ? ratio : ratio*ratio),c-f+power*(a-b));
}
} // namespace detail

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
  std::vector<Cell> cells;
  std::vector<detail::Sum> total(mesh.size()+1);
  std::vector<std::vector<Complex>> slopes;
  for (const auto &b : s.bands()) slopes.push_back(detail::slopes(b.grid,b.density,b.interpolation));
  auto accumulate = [&](const Cell &c, double sign) {
    // A cell exceeding the entire budget must be split anyway. Never
    // subtract its potentially enormous bound from a sum of small errors.
    if (c.worst > atol) return;
    for (size_t j = 0; j < total.size(); ++j) total[j] += sign*c.error[j];
  };
  auto add = [&](double l, double r, size_t first, size_t end) {
    const bool discrete = end > first;
    const double unit = r == l ? 1. : r-l;
    detail::require(std::isfinite(unit),"Unrepresentable compression cell width");
    auto moment = [&](unsigned k, double center) {
      detail::Sum sum;
      if (discrete) {
        for (size_t j = first; j < end; ++j)
          sum += levels[j].weight*std::pow((levels[j].energy-center)/unit,int(k));
      } else for (size_t i = 0; i < s.bands().size(); ++i) {
        const auto &b = s.bands()[i];
        const double a = std::max(l,b.window.first), u = std::min(r,b.window.second);
        if (a >= u) continue;
        const auto &x = b.grid;
        for (size_t j = std::upper_bound(x.begin(),x.end(),a)-x.begin(); j < x.size() && x[j-1] < u; ++j) {
          const auto p = detail::piece(b,slopes[i],j,std::max(a,x[j-1]),std::min(u,x[j]));
          sum += detail::band_moment(b,p,k,unit,center);
        }
      }
      return sum.value().real();
    };
    const double m = std::midpoint(l,r), w = moment(0,m);
    detail::require(w > 0,"Unresolved mass in compression cell");
    const double e = std::clamp(std::fma(unit,moment(1,m)/w,m),l,r);
    const double first_error = std::abs(moment(1,e)), v = moment(2,e);
    detail::require(v > 0 || l == r,"Unresolved variance in compression cell");
    Cell c{l,r,first,end,discrete,{e,w},std::vector<double>(total.size()),0.};
    for (size_t j = 0; j < mesh.size(); ++j) {
      const auto z = mesh[j];
      const double d = std::abs(z-e), near = std::abs(z-std::clamp(z.real(),l,r));
      c.error[j] = detail::compression_term(first_error,unit,d,1,d)+detail::compression_term(v,unit,d,2,near);
    }
    if (temperature) {
      const double t = *temperature;
      // |f'| <= 1/(4T), |f''| <= 1/(6 sqrt(3) T^2).
      c.error.back() = .25*detail::compression_term(first_error,unit,t,1)
                     + detail::compression_term(v,unit,t,2)/(12*std::sqrt(3.));
    }
    c.worst = *std::max_element(c.error.begin(),c.error.end());
    accumulate(c,1.);
    if (c.worst) {
      cells.push_back(std::move(c));
      std::push_heap(cells.begin(),cells.end());
    } else lines.push_back(c.pole);
  };
  for (auto [l,r] : s.continuum_support()) add(l,r,0,0);
  if (!preserve_poles && !levels.empty()) add(levels.front().energy,levels.back().energy,0,levels.size());
  auto within_budget = [&] {
    return std::ranges::all_of(total,[&](const auto &v) { return v.value().real() <= atol; });
  };
  size_t next_check = 64;
  for (;;) {
    if (lines.size()+cells.size() > max_poles) throw std::runtime_error("Compression exceeded max_poles");
    if (cells.empty() || (cells.front().worst <= atol && (cells.size() >= next_check || within_budget()))) {
      // Only a fresh sum of nonnegative contributions can certify convergence.
      total.assign(total.size(),{});
      for (const auto &c : cells) accumulate(c,1.);
      if (within_budget()) break;
      next_check = 2*cells.size();
    }
    std::pop_heap(cells.begin(),cells.end());
    const auto c = std::move(cells.back());
    cells.pop_back();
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
  for (const auto &c : cells) lines.push_back(c.pole);
  Compression result{Spectrum::from_poles(std::move(lines)).merge_poles(),{},total.back().value().real()};
  for (size_t j = 0; j < mesh.size(); ++j) result.bounds.push_back(total[j].value().real());
  return result;
}

} // namespace zeleno
