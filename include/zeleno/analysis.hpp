// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "diagnostics.hpp"

namespace zeleno {

struct LowEnergy {
  double half_width;
  size_t points;
  double z;
  double damping;
  double rms_residual;
};

namespace detail {
// Centered regression avoids the normal equations for unscaled energies.
inline std::pair<double,double> line(std::span<const double> x, std::span<const double> y) {
  const double mx = std::accumulate(x.begin(),x.end(),0.)/x.size();
  const double my = std::accumulate(y.begin(),y.end(),0.)/y.size();
  double xx = 0, xy = 0;
  for (size_t j = 0; j < x.size(); ++j) {
    xx += (x[j]-mx)*(x[j]-mx);
    xy += (x[j]-mx)*(y[j]-my);
  }
  if (!(xx > 0)) throw std::domain_error("Singular low-energy fit");
  return {my-mx*(xy/xx),xy/xx};
}
} // namespace detail

// Local retarded self-energy, Re Sigma = a+b*w, -Im Sigma = c+d*w^2.
inline LowEnergy low_energy(std::span<const double> omega, std::span<const Complex> sigma, double half_width) {
  detail::check_table(omega,sigma);
  detail::require(half_width > 0 && std::isfinite(half_width), "Invalid fit width");
  std::vector<double> x, x2, re, gamma;
  for (size_t j = 0; j < omega.size(); ++j) {
    if (std::abs(omega[j]) > half_width) continue;
    x.push_back(omega[j]/half_width);
    x2.push_back(x.back()*x.back());
    re.push_back(sigma[j].real());
    gamma.push_back(-sigma[j].imag());
  }
  detail::require(x.size() >= 3 && x.front() < 0 && x.back() > 0, "Fit needs at least three points spanning zero");
  const auto [a,b] = detail::line(x,re);
  const auto [c,d] = detail::line(x2,gamma);
  const double denom = 1-b/half_width;
  if (denom == 0) throw std::domain_error("Undefined quasiparticle residue");
  double error = 0;
  for (size_t j = 0; j < x.size(); ++j)
    error += std::norm(Complex(re[j]-a-b*x[j], gamma[j]-c-d*x2[j]));
  return {half_width,x.size(),detail::checked(1./denom).real(),detail::checked(c).real(),
          detail::checked(std::sqrt(error/x.size())).real()};
}

// Compare two explicitly selected windows, without certifying a Fermi liquid.
inline Report diagnose_low_energy(std::span<const double> omega, std::span<const Complex> sigma,
                                  double inner, double outer, double z_tolerance, double resolution) {
  detail::require(inner < outer && z_tolerance >= 0 && std::isfinite(z_tolerance) &&
                  resolution >= 0 && std::isfinite(resolution), "Invalid fit comparison settings");
  const auto a = low_energy(omega,sigma,inner), b = low_energy(omega,sigma,outer);
  detail::require(a.points < b.points, "Fit windows select identical samples");
  const bool stable = std::abs(a.z-b.z) <= z_tolerance;
  const bool unresolved = std::abs(a.damping) <= std::max(resolution,std::abs(a.damping-b.damping));
  return {{"Quasiparticle weight",stable ? Status::pass : Status::inconclusive,a.z,b.z,{},
           stable ? "Stable between the supplied windows" : "Sensitive to fitting interval"},
          {"Zero-frequency damping",unresolved ? Status::inconclusive : a.damping < 0 ? Status::fail : Status::pass,
           a.damping,b.damping,0.,unresolved ? "Below resolution or window drift" : "Inner and outer estimates"}};
}

// Absolute integrated difference between two real linear interpolants on a common mesh.
inline double spectral_distance(std::span<const double> x, std::span<const double> a, std::span<const double> b) {
  detail::check_grid(x);
  detail::require(a.size() == x.size() && b.size() == x.size(), "Incompatible spectrum lengths");
  detail::Sum sum;
  for (size_t j = 1; j < x.size(); ++j) {
    const double l = a[j-1]-b[j-1], r = a[j]-b[j];
    detail::require(std::isfinite(l) && std::isfinite(r), "Nonfinite spectral difference");
    const double u = std::abs(l), v = std::abs(r);
    double mean = u/2+v/2;
    if ((l < 0) != (r < 0)) {
      const double q = std::min(u,v)/std::max(u,v);
      mean = (std::max(u,v)/2)*(1+q*q)/(1+q);
    }
    sum += (x[j]-x[j-1])*mean;
  }
  return sum.value().real();
}

// Connected interval containing zero with A <= cutoff. Missing crossings
// and a resolved center are distinct: neither implies a hard spectral gap.
struct Suppression {
  bool suppressed;
  std::optional<double> left, right;
};

inline Suppression suppression(std::span<const double> x, std::span<const double> a, double cutoff) {
  detail::check_grid(x);
  detail::require(a.size() == x.size() && x.front() < 0 && x.back() > 0 &&
                  std::isfinite(cutoff) && cutoff >= 0, "Invalid threshold or support");
  for (double y : a) detail::require(y >= 0 && std::isfinite(y), "Expected nonnegative spectral density");
  const size_t k = std::lower_bound(x.begin(),x.end(),0.)-x.begin();
  const double center = std::lerp(a[k-1],a[k],-x[k-1]/(x[k]-x[k-1]));
  if (center > cutoff) return {false,{},{}};
  auto crossing = [&](size_t j) {
    return std::lerp(x[j-1],x[j],(cutoff-a[j-1])/(a[j]-a[j-1]));
  };
  Suppression result{true,{},{}};
  for (size_t j = k; j > 0; --j)
    if (a[j-1] > cutoff) { result.left = crossing(j); break; }
  for (size_t j = k; j < x.size(); ++j)
    if (a[j] > cutoff) { result.right = crossing(j); break; }
  return result;
}

} // namespace zeleno
