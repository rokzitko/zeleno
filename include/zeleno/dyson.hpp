// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"

namespace zeleno {

struct DysonResult {
  Complex value;
  double cancellation;
};

namespace detail {
inline Complex inverse(Complex v) {
  require(finite(v), "Nonfinite Dyson input");
  if (v == 0.0) throw std::domain_error("Singular Dyson equation");
  return checked(1.0/v);
}
inline double cancellation(Complex a, Complex b, Complex difference) {
  if (difference == 0.0) return std::numeric_limits<double>::infinity();
  return std::abs(a/difference)+std::abs(b/difference);
}
} // namespace detail

inline DysonResult dyson(Complex g0, Complex sigma) {
  const Complex a = detail::inverse(g0);
  return {detail::inverse(a-sigma),detail::cancellation(a,sigma,a-sigma)};
}

inline DysonResult self_energy(Complex g0, Complex g) {
  const Complex a = detail::inverse(g0), b = detail::inverse(g);
  return {detail::checked(a-b),detail::cancellation(a,b,a-b)};
}

inline Complex improved_self_energy(Complex hartree, Complex g, Complex left, Complex right, Complex irreducible) {
  return detail::checked(hartree + irreducible - left*detail::inverse(g)*right);
}

} // namespace zeleno
