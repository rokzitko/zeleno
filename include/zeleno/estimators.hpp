// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "dyson.hpp"
#include <optional>

namespace zeleno {

struct SelfEnergyScan {
  std::vector<Complex> raw, corrected;
  size_t violations, clipped;
  double minimum_damping, frequency;
};

// Report the sign of the original retarded damping independently of
// any positive floor imposed on the returned copy.
inline SelfEnergyScan scan_self_energy(std::span<const double> omega, std::span<const Complex> sigma,
                                       double floor = 0.) {
  detail::check_table(omega,sigma);
  detail::require(floor >= 0 && std::isfinite(floor), "Invalid damping floor");
  SelfEnergyScan result{{sigma.begin(),sigma.end()},{},0,0,-sigma.front().imag(),omega.front()};
  result.corrected = result.raw;
  for (size_t j = 0; j < omega.size(); ++j) {
    const double damping = -sigma[j].imag();
    if (damping < result.minimum_damping) {
      result.minimum_damping = damping;
      result.frequency = omega[j];
    }
    if (damping < 0) ++result.violations;
    if (damping < floor) {
      ++result.clipped;
      result.corrected[j].imag(-floor);
    }
  }
  return result;
}

struct EstimatorComparison {
  SelfEnergyScan ratio, symmetric;
  double max_difference, frequency;
};

inline EstimatorComparison compare_self_energy(std::span<const double> omega, double hartree,
    std::span<const Complex> g, std::span<const Complex> left, std::span<const Complex> right,
    std::span<const Complex> composite, double floor = 0.) {
  for (auto v : {g,left,right,composite}) detail::check_table(omega,v);
  detail::require(std::isfinite(hartree), "Nonfinite Hartree term");
  std::vector<Complex> ratio, symmetric;
  double worst = 0., frequency = omega.front();
  for (size_t j = 0; j < omega.size(); ++j) {
    symmetric.push_back(improved_self_energy(hartree,g[j],left[j],right[j],composite[j]));
    ratio.push_back(detail::checked(left[j]/g[j]));
    const double diff = detail::checked(std::abs(ratio.back()-symmetric.back())).real();
    if (diff > worst) {
      worst = diff;
      frequency = omega[j];
    }
  }
  return {scan_self_energy(omega,ratio,floor),scan_self_energy(omega,symmetric,floor),worst,frequency};
}

// Scalar reciprocal correlators only (F_l = F_r). Use the Schur complement
// of the spectral matrix below the crossover interval [lo,hi] and blend into
// the imaginary part of the full complex estimator. For exact correlators the
// Schur complement is -1/(1/|Im Sigma| + 1/Gamma), Gamma = Im(1/G) - |Im Sigma|:
// it is accurate only where |Im Sigma| << Gamma, so the interval is required.
inline SelfEnergyScan spectral_self_energy(std::span<const double> omega, double hartree,
    std::span<const Complex> g, std::span<const Complex> f, std::span<const Complex> composite,
    std::pair<double,double> crossover, double floor = 0.,
    Interpolation interpolation = Interpolation::linear, KKEndpoint endpoint = KKEndpoint::physical) {
  for (auto v : {g,f,composite}) detail::check_table(omega,v);
  const auto [lo,hi] = crossover;
  detail::require(lo > 0 && hi > lo && std::isfinite(hi), "Invalid crossover interval");
  std::vector<Complex> values;
  for (size_t j = 0; j < omega.size(); ++j) {
    const double w = std::abs(omega[j]);
    double im = 0.;
    if (w < hi) {
      if (g[j].imag() == 0) throw std::domain_error("Zero imaginary Green function");
      im = composite[j].imag()-(f[j].imag()/g[j].imag())*f[j].imag();
    }
    if (w > lo) {
      const double full = improved_self_energy(hartree,g[j],f[j],f[j],composite[j]).imag();
      if (w >= hi) im = full;
      else {
        const auto log_ratio = [lo](double x) {
          return x-lo < lo ? std::log1p((x-lo)/lo) : std::log(x)-std::log(lo);
        };
        const double t = log_ratio(w)/log_ratio(hi);
        im = std::lerp(im,full,std::clamp(t*t*t*(10+t*(-15+6*t)),0.,1.));
      }
    }
    values.emplace_back(0.,im);
  }
  auto result = scan_self_energy(omega,values,floor);
  const auto reconstruct = [&](std::vector<Complex> &v) {
    std::vector<double> im;
    for (auto x : v) im.push_back(x.imag());
    const auto re = kramers_kronig(omega,im,omega,hartree,interpolation,endpoint);
    for (size_t j = 0; j < v.size(); ++j) v[j].real(re[j]);
  };
  reconstruct(result.raw);
  if (result.clipped) reconstruct(result.corrected);
  else result.corrected = result.raw;
  return result;
}

} // namespace zeleno
