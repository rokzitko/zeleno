// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"

namespace zeleno {

enum class Interpolation { linear, steffen };

namespace detail {
// Steffen (1990): a sign change forces a horizontal tangent. Otherwise
// limit the parabolic derivative by twice the smaller secant magnitude.
inline double limited_slope(double left, double right, double fraction) {
  if (left == 0 || right == 0 || std::signbit(left) != std::signbit(right)) return 0;
  const double p = std::lerp(left,right,fraction);
  return std::copysign(std::min({std::abs(p),2*std::abs(left),2*std::abs(right)}),left);
}

inline std::vector<Complex> slopes(std::span<const double> x, std::span<const Complex> y, Interpolation method) {
  if (method == Interpolation::linear || x.empty()) return {};
  require(method == Interpolation::steffen && x.size() >= 3, "Steffen interpolation requires at least three knots");
  auto secant = [&](size_t j) { return checked((y[j+1]-y[j])/(x[j+1]-x[j])); };
  std::vector<Complex> d(x.size());
  Complex previous = d.front() = secant(0);
  for (size_t j = 1; j+1 < x.size(); ++j) {
    const Complex next = secant(j);
    const double fraction = (x[j]-x[j-1])/(x[j+1]-x[j-1]);
    d[j] = {limited_slope(previous.real(),next.real(),fraction),
            limited_slope(previous.imag(),next.imag(),fraction)};
    previous = next;
  }
  d.back() = previous;
  return d;
}

// On t=(E-a)/h, add t(1-t)[(1-t)l+t*r] to the straight line.
// These corrections vanish identically for the linear representation.
struct Shape {
  Complex l = 0, r = 0;
};

inline Shape shape(std::span<const Complex> d, size_t j, double h, Complex delta) {
  if (d.empty()) return {};
  return {checked(h*d[j-1]-delta),checked(delta-h*d[j])};
}

inline Complex interpolate(Complex left, Complex right, Shape s, double t) {
  return checked((1-t)*left+t*right + t*(1-t)*((1-t)*s.l+t*s.r));
}
} // namespace detail
} // namespace zeleno
