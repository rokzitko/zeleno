// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"
#include <numeric>

namespace zeleno {

namespace detail {
// Integral of exp(i*w*(t-origin)) times each linear piece. Use the
// derivative of sinc for the odd part, expanding at the removable zero.
inline Complex fourier_sum(std::span<const double> t, std::span<const Complex> values,
                           double omega, double origin) {
  require(std::isfinite(omega) && std::isfinite(origin), "Invalid Fourier argument");
  Sum result;
  for (size_t j = 1; j < t.size(); ++j) {
    const double h = (t[j]-t[j-1])/2, u = omega*h;
    const double even = u == 0 ? 1 : std::sin(u)/u;
    const double odd = std::abs(u) < 0.02 ? u*(1./3 - u*u*(1./30 - u*u*(1./840 - u*u/45360)))
                                          : (even-std::cos(u))/u;
    const double phase = omega*(std::midpoint(t[j-1],t[j])-origin);
    result += std::polar(h,phase)*(even*(values[j]+values[j-1])+Complex(0,odd)*(values[j]-values[j-1]));
  }
  return result.value();
}
} // namespace detail

inline Complex fourier(std::span<const double> t, std::span<const Complex> values, double omega, double origin = 0) {
  detail::check_table(t,values);
  return detail::fourier_sum(t,values,omega,origin);
}

inline Complex tau_to_iw(std::span<const double> tau, std::span<const Complex> values, int n,
                         Statistics statistics = Statistics::fermion) {
  detail::check_table(tau,values);
  detail::require(tau.front() == 0, "Imaginary time must begin at zero");
  return detail::fourier_sum(tau,values,matsubara(n,tau.back(),statistics),0);
}

// Ordered full mesh, n=-N,...,N-1 (fermions) or -N,...,N (bosons).
// Sum the first two asymptotic terms analytically outside and inside the mesh.
inline Complex iw_to_tau(std::span<const Complex> values, double beta, double tau,
                         Complex m0 = 0, Complex m1 = 0, Statistics statistics = Statistics::fermion) {
  const bool fermion = statistics == Statistics::fermion;
  detail::require(!values.empty() && values.size()%2 == size_t(!fermion) &&
                  values.size() <= size_t(std::numeric_limits<int>::max()), "Invalid full Matsubara mesh length");
  detail::require(beta > 0 && std::isfinite(beta) && tau >= 0 && tau <= beta, "Expected 0 <= tau <= beta");
  detail::require(detail::finite(m0) && detail::finite(m1), "Nonfinite moment");
  const double s = tau/beta;
  detail::Sum result;
  if (fermion) result += -0.5*m0 + 0.5*(tau-0.5*beta)*m1;
  else result += (s-0.5)*m0 - (0.5*beta)*(s*s-s+1./6)*m1;
  int n = -int(values.size()/2);
  for (auto v : values) {
    detail::require(detail::finite(v), "Nonfinite Matsubara sample");
    const Complex iw(0,matsubara(n++,beta,statistics));
    if (iw != 0.0) v -= (m0+m1/iw)/iw;
    result += v*std::exp(-iw*tau)/beta;
  }
  return result.value();
}

} // namespace zeleno
