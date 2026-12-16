// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "causality.hpp"
#include "sums.hpp"

namespace zeleno {

struct SpectralBounds {
  Interval pole, window, exterior;
  std::optional<double> gap_upper;
};

namespace detail {
inline void check_bound_inputs(std::span<const Complex> values, std::span<const double> errors,
                               double mass, std::optional<double> second) {
  check_data(values,errors,0.);
  require(mass > 0 && std::isfinite(mass) && (!second || (*second >= 0 && std::isfinite(*second))),
          "Expected positive mass and a nonnegative second moment bound");
}

inline Interval physical_interval(double lo, double hi, double mass) {
  require(!std::isnan(lo) && !std::isnan(hi) && lo <= hi && lo <= mass && hi >= 0.,
          "Empty interval: incompatible measurements or assumptions");
  return {std::max(0.,lo),std::min(mass,hi)};
}
} // namespace detail

// Evaluate on one vertical line z = center + i eta. The optional second
// moment is about that center. Endpoints belong to the closed window.
inline SpectralBounds spectral_bounds(std::span<const double> eta, std::span<const Complex> values,
                                      double radius, std::span<const double> errors = {},
                                      bool isolated = false, double mass = 1.,
                                      std::optional<double> second_moment = {},
                                      std::optional<double> support_radius = {}) {
  detail::check_bound_inputs(values,errors,mass,second_moment);
  detail::require(eta.size() == values.size() && radius > 0 && std::isfinite(radius),
                  "Expected one height per sample and a finite positive radius");
  double lower = 0., upper = mass, pole = mass;
  std::optional<double> gap = support_radius;
  if (support_radius) {
    detail::require(*support_radius > 0 && std::isfinite(*support_radius),"Expected a positive support radius");
    if (*support_radius <= radius) lower = mass;
  }
  // An endpoint at exactly radius is in the window but is not a
  // central line, even with isolation. Keep these lower bounds separate.
  double central = support_radius && *support_radius < radius ? mass : 0.;
  if (second_moment) {
    central = std::max(central,mass-*second_moment/radius/radius);
    const double r = std::sqrt(*second_moment)/std::sqrt(mass);
    if (std::isfinite(r) && (!gap || r < *gap)) gap = r;
  }
  for (size_t j = 0; j < eta.size(); ++j) {
    const double h = eta[j];
    detail::require(h > 0 && std::isfinite(h),"Expected finite positive imaginary offsets");
    const double p = detail::checked(-h*values[j].imag()).real();
    const double e = (errors.empty() ? 0. : h*errors[j])+16*std::numeric_limits<double>::epsilon()*mass;
    const auto [a,b] = detail::physical_interval(p-e,p+e,mass);
    // a <= integral h^2/(h^2+x^2) dA <= b. Bound the kernel on
    // either side of radius, avoiding infinity times zero at saturation.
    const double ratio = h/radius, inv = radius/h;
    central = std::max(central,a == mass ? mass : a-(mass-a)*ratio*ratio);
    upper = std::min(upper,b == 0 ? 0. : b+b*inv*inv);
    pole = std::min(pole,b);
    if (support_radius) {
      // The exterior kernel is at least h^2/(h^2+D^2). Apply that
      // floor to the pole and, for radius < D, to the window bound.
      const double scale = h/(*support_radius);
      const double cap = b == mass ? mass : b-(mass-b)*scale*scale;
      detail::require(cap >= 0.,"Sample incompatible with bounded support");
      pole = std::min(pole,cap);
      if (radius < *support_radius) {
        const double r = radius/(*support_radius);
        upper = std::min(upper,cap == 0. ? 0. : (cap+cap*inv*inv)/((1-r)*(1+r)));
      }
    }
    if (a > 0) {
      const double r = h*(std::sqrt(mass-a)/std::sqrt(a));
      if (std::isfinite(r) && (!gap || r < *gap)) gap = r;
    }
    if (second_moment)
      detail::require(b >= mass/(1.+*second_moment/h/h/mass),"Incompatible second moment and sample");
  }
  const auto w = detail::physical_interval(std::max(lower,central),upper,mass);
  return {detail::physical_interval(isolated ? central : 0.,std::min(pole,upper),mass),
          w,{mass-w.second,mass-w.first},gap};
}

// Positive frequencies only, starting at pi/beta. The leading omitted
// real term is -M1/w^2. The residual is bounded by M2/(2 w^3).
inline Interval occupation_bounds(std::span<const Complex> values, double beta, double second_moment,
                                  std::optional<double> first_moment = {}, std::span<const double> errors = {},
                                  double mass = 1., double first_error = 0.) {
  detail::check_bound_inputs(values,errors,mass,second_moment);
  detail::require(beta > 0 && std::isfinite(beta) && first_error >= 0 && std::isfinite(first_error) &&
                  (first_moment ? std::isfinite(*first_moment) : first_error == 0.),
                  "Invalid beta, first moment or uncertainty");
  detail::Sum sum, uncertainty;
  sum += .5*mass;
  // Integrate the convex inverse powers over unit cells centered at n+1/2.
  const double n = double(values.size());
  const double tail2 = beta/(2*pi*pi*n);
  const double roundoff = 16*std::numeric_limits<double>::epsilon();
  double tail_error = std::sqrt(mass)*std::sqrt(second_moment)*tail2;
  if (first_moment) {
    detail::require(std::abs(*first_moment)-first_error <= (1+roundoff)*std::sqrt(mass)*std::sqrt(second_moment),
                    "Inconsistent first and second moments");
    const double correction = -(*first_moment)*(beta*(2*detail::omitted_power(n+.5,2,1.)));
    sum += correction;
    uncertainty += roundoff*std::abs(correction);
    tail_error = second_moment*(beta/n)*(beta/n)/(16*pi*pi*pi)+first_error*tail2;
  }
  for (size_t j = 0; j < values.size(); ++j) {
    const double term = 2*(values[j].real()/beta);
    sum += term;
    uncertainty += roundoff*std::abs(term);
    if (!errors.empty()) uncertainty += 2*(errors[j]/beta);
  }
  const double value = sum.value().real(), error = uncertainty.value().real()+tail_error;
  return detail::physical_interval(value-error,value+error,mass);
}
} // namespace zeleno
