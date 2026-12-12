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

namespace detail {
// E = edge/u maps each infinite interval to (0,1]. Cancel the Jacobian
// against the first two inverse powers before evaluating the polynomial.
template<class Kernel>
Complex exterior_thermal(const Spectrum &s, std::span<const Complex> c, Kernel kernel,
                         std::span<const double> rates, double atol) {
  require(!s.grid().empty() && s.grid().front() < 0 && s.grid().back() > 0, "Completion needs a grid spanning zero");
  require(!c.empty() && c.size() <= 17 && c[0] == 0. && (c.size() == 1 || c[1] == 0.),
          "Finite spectral mass requires zero constant and inverse-linear coefficients");
  for (auto v : c) require(finite(v), "Nonfinite exterior coefficient");
  Sum total;
  for (double edge : {s.grid().front(),s.grid().back()}) {
    const double r = std::abs(edge);
    std::vector<double> cuts{0.,1.};
    for (double rate : rates) {
      const double scale = rate*r;
      for (double t : {scale/32,scale,32*scale}) if (t > 0 && t < 1) cuts.push_back(t);
    }
    std::sort(cuts.begin(),cuts.end());
    const auto f = [&](double u) {
      Complex y = 0.;
      for (size_t j = c.size(); j > 2; --j) y = c[j-1]+(u/edge)*y;
      return (y/r)*kernel(edge/u);
    };
    for (size_t j = 1; j < cuts.size(); ++j)
      if (cuts[j] > cuts[j-1]) total += integrate(f,cuts[j-1],cuts[j],atol/(2*cuts.size()));
  }
  return total.value();
}
} // namespace detail

inline Complex completed_occupation(const Spectrum &s, double temperature, std::span<const Complex> coefficients,
                                     double atol = 1e-11) {
  const auto compact = s.occupation(temperature,atol/2);
  const std::array rates{temperature == 0 ? 0. : 1/temperature};
  const auto kernel = [=](double e) { return fermi(e,temperature); };
  return detail::checked(compact+detail::exterior_thermal(s,coefficients,kernel,rates,atol/2));
}

inline Complex completed_imaginary_time(const Spectrum &s, double tau, double beta, std::span<const Complex> coefficients,
                                         double atol = 1e-11) {
  const auto compact = s.imaginary_time(tau,beta,atol/2);
  const std::array rates{beta,tau,beta-tau};
  const auto kernel = [=](double e) { return detail::tau_kernel(e,tau,beta,Statistics::fermion); };
  return detail::checked(compact+detail::exterior_thermal(s,coefficients,kernel,rates,atol/2));
}

inline Complex completed_boson_time(const Spectrum &s, double tau, double beta, std::span<const Complex> coefficients,
                                    Complex static_weight = 0., double atol = 1e-11) {
  const auto compact = s.boson_time(tau,beta,static_weight,atol/2);
  const std::array rates{beta,tau,beta-tau};
  const auto kernel = [=](double e) { return detail::tau_kernel(e,tau,beta,Statistics::boson); };
  return detail::checked(compact+detail::exterior_thermal(s,coefficients,kernel,rates,atol/2));
}

} // namespace zeleno
