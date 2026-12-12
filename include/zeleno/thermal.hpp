// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "fourier.hpp"
#include "spectrum.hpp"

namespace zeleno {

// Sum the higher powers only over OMITTED Matsubara pairs. Subtracting
// M_k/(i omega)^k+1 at the first frequencies can destroy the low-energy
// signal at large beta. A Laplace integral sums the missing geometric series.
inline Complex iw_to_tau_moments(std::span<const Complex> values, double beta, double tau,
    std::span<const Complex> moments, Statistics statistics = Statistics::fermion, double atol = 1e-12) {
  detail::require(moments.size() <= 17 && atol > 0 && std::isfinite(atol), "Invalid moment count or tolerance");
  for (auto v : moments) detail::require(detail::finite(v), "Nonfinite moment");
  const auto base = iw_to_tau(values,beta,tau,moments.empty() ? 0. : moments[0],
                              moments.size() < 2 ? 0. : moments[1],statistics);
  if (moments.size() <= 2) return base;
  const double a = .5*(double(values.size())+1);
  const double inv = beta/(2*pi*a);
  const double s = tau <= beta/2 ? tau/beta : (tau-beta)/beta;
  const double sign = tau > beta/2 && statistics == Statistics::fermion ? -1. : 1.;
  const Complex phase = sign*std::polar(1.,-2*pi*std::remainder(a*s,1.));
  const auto integral = [&](double v) {
    const double u = v/(1-v);
    if (u > 745) return Complex{};
    const double decay = std::exp(-u/a), sine = std::sin(pi*s);
    const Complex denominator(-std::expm1(-u/a)+2*decay*sine*sine,decay*std::sin(2*pi*s));
    const Complex series = phase/denominator;
    Complex factor(0,-inv);
    detail::Sum sum;
    for (size_t k = 1; k < moments.size(); ++k) {
      factor *= Complex(0,-u*inv/k);
      if (k >= 2 && moments[k] != 0.) sum += moments[k]*(series*factor).real();
    }
    return sum.value()*(2*std::exp(-u)/beta/(1-v)/(1-v));
  };
  detail::Sum result;
  result += base;
  const double boundary = 2*pi*a*std::abs(s);
  std::vector<double> cuts{0.,.5,.9,.98,1.};
  if (boundary > 0 && boundary < 1.) cuts.push_back(boundary/(1+boundary));
  std::sort(cuts.begin(),cuts.end());
  for (size_t i = 1; i < cuts.size(); ++i)
    if (cuts[i-1] < cuts[i]) result += detail::integrate(integral,cuts[i-1],cuts[i],atol/cuts.size());
  return result.value();
}

inline std::vector<Complex> iw_to_tau_moments(std::span<const Complex> values, double beta, std::span<const double> tau,
    std::span<const Complex> moments, Statistics statistics = Statistics::fermion, double atol = 1e-12) {
  return detail::sample(tau,[&](double t) { return iw_to_tau_moments(values,beta,t,moments,statistics,atol); });
}

} // namespace zeleno
