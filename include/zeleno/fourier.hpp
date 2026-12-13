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
    // Cancel opposite endpoints first. For a displaced time window remove
    // the common origin first, before rounding a half-step at large times.
    const double mid = t[j-1] < 0 && t[j] > 0 ? std::midpoint(t[j-1],t[j])-origin
                                               : std::midpoint(t[j-1]-origin,t[j]-origin);
    const double phase = omega*mid;
    result += std::polar(h,phase)*(even*(values[j]+values[j-1])+Complex(0,odd)*(values[j]-values[j-1]));
  }
  return result.value();
}
} // namespace detail

// Unlike matsubara(n,beta), return the complex arguments i*omega_n.
inline std::vector<Complex> matsubara_grid(int count, double beta, Statistics statistics = Statistics::fermion,
                                           bool full = false) {
  detail::require(count > 0 && count <= std::numeric_limits<int>::max()/2, "Invalid positive frequency count");
  std::vector<Complex> grid;
  for (int n = full ? -count : 0; n < count + int(statistics == Statistics::boson); ++n)
    grid.emplace_back(0.,matsubara(n,beta,statistics));
  return grid;
}

enum class MatsubaraLayout { full, positive_conjugate };

// Coordinates in solver files are real omega_n. Only reflect when the
// caller explicitly asserts the scalar conjugation property.
inline std::vector<Complex> matsubara_values(std::span<const double> omega, std::span<const Complex> values,
                                             double beta, Statistics statistics = Statistics::fermion,
                                             MatsubaraLayout layout = MatsubaraLayout::full, double rtol = 1e-10) {
  const bool reflect = layout == MatsubaraLayout::positive_conjugate;
  const int zero = statistics == Statistics::boson;
  detail::require(omega.size() == values.size() && !omega.empty() &&
                  omega.size() <= size_t(std::numeric_limits<int>::max()/2), "Invalid Matsubara table size");
  const int size = int(omega.size());
  detail::require(reflect || size%2 == zero, "Invalid full Matsubara mesh length");
  detail::require(rtol >= 0 && rtol < 1, "Invalid frequency tolerance");
  const double spacing = matsubara(1,beta,Statistics::boson);
  for (int i = 0; i < size; ++i) {
    const double w = matsubara(reflect ? i : i-size/2,beta,statistics);
    detail::require(detail::finite(values[i]), "Nonfinite Matsubara sample");
    detail::require(std::abs(omega[i]-w) <= std::min(rtol*std::abs(w),spacing/4),
                    "Wrong Matsubara coordinate: check layout, ordering, statistics and beta");
  }
  std::vector<Complex> result;
  if (reflect) {
    detail::require(!zero || values.front().imag() == 0., "Conjugate symmetry requires a real Bose zero mode");
    for (int i = size-1; i >= zero; --i) result.push_back(std::conj(values[i]));
  }
  result.insert(result.end(),values.begin(),values.end());
  return result;
}

inline Complex fourier(std::span<const double> t, std::span<const Complex> values, double omega, double origin = 0) {
  detail::check_table(t,values);
  detail::check_spacing(t,true);
  return detail::fourier_sum(t,values,omega,origin);
}

inline Complex tau_to_iw(std::span<const double> tau, std::span<const Complex> values, int n,
                         Statistics statistics = Statistics::fermion) {
  detail::check_table(tau,values);
  detail::require(tau.front() == 0, "Imaginary time must begin at zero");
  detail::check_spacing(tau,true);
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

inline std::vector<Complex> tau_to_iw(std::span<const double> tau, std::span<const Complex> values,
                                      std::span<const int> indices, Statistics statistics = Statistics::fermion) {
  detail::check_table(tau,values);
  detail::require(tau.front() == 0, "Imaginary time must begin at zero");
  detail::check_spacing(tau,true);
  return detail::sample(indices,[&](int n) {
    return detail::fourier_sum(tau,values,matsubara(n,tau.back(),statistics),0);
  });
}

inline std::vector<Complex> iw_to_tau(std::span<const Complex> values, double beta, std::span<const double> tau,
                                      Complex m0 = 0, Complex m1 = 0, Statistics statistics = Statistics::fermion) {
  return detail::sample(tau,[&](double t) { return iw_to_tau(values,beta,t,m0,m1,statistics); });
}

} // namespace zeleno
