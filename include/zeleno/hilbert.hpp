// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"

namespace zeleno {

namespace detail {
// Integral of the linear interpolant divided by z-E. Near a shared
// knot the two logarithms of zero cancel exactly; omit both together.
inline Complex panel(double a, double b, Complex left, Complex right, Complex z) {
  const double h = b-a;
  const Complex u = z-a, v = z-b;
  const Complex center = u - h/2;
  if (std::abs(center) > h) {
    // Expand about the midpoint instead of subtracting nearly equal logs.
    // Integrate the even and odd terms together, including for signed data.
    const Complex r = (h/center)*0.5;
    Complex result = 0, power = r;
    for (int k = 1; k < 65; k += 2) {
      result += power*((left+right)/double(k) + (right-left)*r/double(k+2));
      power *= r*r;
      if (std::abs(power) < std::abs(r)*1e-18) break;
    }
    return result;
  }
  const Complex slope = right-left;
  const Complex fz = std::abs(u) < std::abs(v) ? left + slope*(u/h) : right + slope*(v/h);
  const Complex log_u = u == 0.0 ? Complex{} : std::log(u);
  const Complex log_v = v == 0.0 ? Complex{} : std::log(v);
  return fz*(log_u-log_v) - slope;
}

inline Complex transform(std::span<const double> x, std::span<const Complex> y, Complex z) {
  require(finite(z), "Nonfinite frequency");
  if (z.imag() == 0) z.imag(0.0); // upper rim, including negative zero
  if ((z == x.front() && y.front() != 0.0) || (z == x.back() && y.back() != 0.0))
    throw std::domain_error("Logarithmic divergence at a nonzero band edge");
  Sum result;
  for (size_t j = 1; j < x.size(); ++j)
    result += panel(x[j-1], x[j], y[j-1], y[j], z);
  return result.value();
}
} // namespace detail

inline Complex hilbert(std::span<const double> x, std::span<const Complex> density, Complex z) {
  detail::check_table(x, density);
  return detail::transform(x, density, z);
}

// Input: signed imaginary part, not -Im G/pi. Output: Re G on a separate mesh.
inline std::vector<double> kramers_kronig(std::span<const double> x, std::span<const double> imaginary,
                                        std::span<const double> omega, double constant = 0) {
  std::vector<Complex> y(imaginary.begin(), imaginary.end());
  detail::check_table(x, y);
  detail::require(std::isfinite(constant), "Nonfinite static term");
  std::vector<double> out;
  out.reserve(omega.size());
  for (double w : omega) out.push_back(detail::checked(constant-detail::transform(x, y, w).real()/pi).real());
  return out;
}

// The product of principal roots has the branch asymptotic to z at infinity.
inline Complex band_root(Complex z, double D) {
  detail::require(D > 0 && std::isfinite(D) && detail::finite(z), "Invalid half-bandwidth or frequency");
  if (z.imag() == 0) z.imag(0.0);
  return detail::checked(std::sqrt(z-D)*std::sqrt(z+D));
}

inline Complex semicircle(Complex z, double D = 1) {
  return detail::checked(2.0/(z+band_root(z, D)));
}

inline Complex chain(Complex z, double D = 1) {
  auto root = band_root(z, D);
  if (root == 0.0) throw std::domain_error("Inverse square-root singularity at the band edge");
  return detail::checked(1.0/root);
}

} // namespace zeleno
