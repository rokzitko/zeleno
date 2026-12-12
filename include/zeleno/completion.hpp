// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"
#include <optional>

namespace zeleno {

template<class T>
struct CompletedTransform {
  T value;
  std::optional<T> exterior;
};

namespace detail {
// Exterior integral on the side starting at e. For q=z/e and n>=1,
// J_n(q) = integral_0^1 u^(n-1)/(q*u-1) du. The negative side has
// reversed orientation. At q=1 keep only the finite part after removal
// of log(1-q); the latter cancels against the interior at a continuous join.
inline void exterior_powers(Sum &sum, Complex z, double e, std::span<const Complex> c, Complex edge) {
  const double sign = e > 0 ? 1. : -1.;
  const Complex q = checked(z/e);
  Complex j = 0.;
  Sum limit;
  limit += c[0];
  for (size_t n = 1; n < c.size(); ++n) {
    Complex weight = c[n];
    for (size_t k = 0; k < n; ++k) weight = checked(weight/e);
    if (z == e) {
      if (n > 1) j += 1./double(n-1);
      limit += weight;
    } else if (std::abs(q) < 0.875) {
      // Forward recurrence is unstable near zero. Sum the constant
      // separately to retain the odd part for nearly symmetric tails.
      sum += -sign*weight/double(n);
      if (weight == 0.) continue;
      Complex term = q;
      for (size_t k = 1; k < 320 && term != 0.; ++k) {
        sum += -sign*weight*term/double(n+k);
        term *= q;
        if (std::abs(term) < 1e-19*std::abs(q)) break;
      }
      continue;
    } else if (n == 1) {
      // Form the difference before scaling. Preserve the signed zero
      // selecting the retarded or advanced rim on either half-axis.
      j = std::log(Complex((e-z.real())/e,-z.imag()/e))/q;
    } else j = (j+1./double(n-1))/q;
    sum += sign*weight*j;
  }
  if (z == e) {
    const double scale = std::max(std::abs(edge),std::abs(limit.value()));
    if (std::abs(edge-limit.value()) > 32*std::numeric_limits<double>::epsilon()*scale)
      throw std::domain_error("Logarithmic divergence at a spectral jump");
  }
}

// Symmetric cutoff at infinity for the common constant exterior density.
inline Complex exterior_constant(double a, double b, Complex z) {
  if (std::abs(z) < 0.5*std::min(-a,b)) {
    const auto log_one_minus = [](Complex q) {
      return Complex(0.5*std::log1p(std::norm(q)-2*q.real()),std::atan2(-q.imag(),1-q.real()));
    };
    const double ratio = std::abs(b+a) < -a/2 ? std::log1p((b+a)/(-a)) : std::log(b)-std::log(-a);
    return ratio+log_one_minus(z/b)-log_one_minus(z/a);
  }
  return Complex(0,z.imag() < 0 ? pi : -pi)-panel(a,b,1.,1.,{},z,0,0.);
}
} // namespace detail

// The coefficients describe the density outside [a,b], not moments of
// the propagator. Keep compact Spectrum operations independent of them.
inline CompletedTransform<Complex> completed_transform(const Spectrum &s, Complex z,
    std::span<const Complex> coefficients, Complex constant = 0.) {
  const auto &x = s.grid();
  detail::require(!x.empty() && x.front() < 0 && x.back() > 0, "Completion needs a grid spanning zero");
  detail::require(!coefficients.empty() && coefficients.size() <= 17, "Expected powers 0 through at most 16");
  detail::require(detail::finite(z) && detail::finite(constant), "Nonfinite frequency or static term");
  for (auto v : coefficients) detail::require(detail::finite(v), "Nonfinite exterior coefficient");
  if (z.imag() == 0.) z.imag(0.);
  const double a = x.front(), b = x.back();
  detail::Sum tails, total;
  detail::exterior_powers(tails,z,a,coefficients,s.density().front());
  detail::exterior_powers(tails,z,b,coefficients,s.density().back());
  total += constant;
  if (z != a && z != b) {
    tails += coefficients[0]*detail::exterior_constant(a,b,z);
    total += s(z);
    total += tails.value();
    return {total.value(),tails.value()};
  }

  // Subtract the joining density over the entire interior. Combine its
  // box transform with both exterior logarithms before taking the limit.
  const auto edge = z == a ? s.density().front() : s.density().back();
  auto shifted = s.density();
  for (auto &v : shifted) v -= edge;
  const double finite_log = (z == a ? -1. : 1.)*std::log((b-a)/std::abs(z.real()));
  tails += (edge-coefficients[0])*finite_log;
  total += Spectrum(x,std::move(shifted),s.poles(),s.interpolation())(z);
  total += Complex(0,-pi)*edge;
  total += tails.value();
  return {total.value(),edge == 0. ? std::optional{tails.value()} : std::nullopt};
}

} // namespace zeleno
