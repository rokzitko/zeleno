// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "warnings.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

namespace zeleno {

using Complex = std::complex<double>;
inline constexpr double pi = std::numbers::pi;
enum class Statistics { fermion, boson };

namespace detail {
inline void require(bool condition, const char *why) {
  if (!condition) throw std::invalid_argument(why);
}

inline bool finite(Complex z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

inline Complex checked(Complex z) {
  if (!finite(z)) throw std::overflow_error("Nonfinite numerical result");
  return z;
}

template<class T, class Function>
std::vector<Complex> sample(std::span<const T> points, Function evaluate) {
  std::vector<Complex> result;
  result.reserve(points.size());
  WarningBatch warnings;
  for (auto x : points) {
    warnings.index = result.size();
    result.push_back(evaluate(x));
  }
  warnings.flush();
  return result;
}

inline void check_grid(std::span<const double> grid) {
  require(grid.size() >= 2, "A mesh needs at least two points");
  require(std::isfinite(grid.back() - grid.front()), "Nonfinite mesh width");
  for (size_t j = 1; j < grid.size(); ++j)
    require(grid[j] > grid[j-1], "Mesh points must be strictly increasing and finite");
}

inline void check_table(std::span<const double> x, std::span<const Complex> y) {
  check_grid(x);
  require(x.size() == y.size(), "Mesh and data lengths differ");
  for (auto v : y) require(finite(v), "Nonfinite sample");
}

// Neumaier summation, independently for the two components.
class Sum {
  double re = 0, im = 0, cr = 0, ci = 0;
  static void add(double v, double &s, double &c) {
    const double t = s + v;
    c += std::abs(s) >= std::abs(v) ? (s - t) + v : (v - t) + s;
    s = t;
  }
public:
  void operator+=(Complex v) {
    add(v.real(), re, cr);
    add(v.imag(), im, ci);
  }
  Complex value() const { return checked({re + cr, im + ci}); }
};
} // namespace detail

inline double matsubara(int n, double beta, Statistics statistics = Statistics::fermion) {
  detail::require(beta > 0 && std::isfinite(beta), "beta must be finite and positive");
  return detail::checked((2.0*n + (statistics == Statistics::fermion ? 1 : 0))*pi/beta).real();
}

inline double fermi(double energy, double temperature) {
  detail::require(temperature >= 0 && std::isfinite(temperature) && std::isfinite(energy),
                  "Expected finite energy and nonnegative finite temperature");
  if (temperature == 0) return energy == 0 ? 0.5 : double(energy < 0);
  const double a = std::exp(-std::abs(energy)/temperature);
  return energy >= 0 ? a/(1+a) : 1/(1+a);
}

} // namespace zeleno
