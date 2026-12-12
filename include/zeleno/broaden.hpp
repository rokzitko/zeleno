// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"

namespace zeleno {

enum class Kernel { gaussian, lorentzian, log_gaussian };

// Normalized broadened density, retaining signed and complex weights.
// For complex residues this alone is NOT -Im G/pi.
inline std::vector<Complex> broaden(std::span<const Pole> poles, std::span<const double> omega,
                                    double width, Kernel kernel = Kernel::gaussian) {
  detail::require(width > 0 && std::isfinite(width), "Invalid broadening width");
  for (auto [e,w] : poles) {
    detail::require(std::isfinite(e) && detail::finite(w), "Nonfinite pole");
    detail::require(kernel != Kernel::log_gaussian || e != 0, "Cannot log-broaden a zero pole");
  }
  std::vector<Complex> out;
  out.reserve(omega.size());
  for (double x : omega) {
    detail::require(std::isfinite(x), "Nonfinite frequency");
    detail::Sum sum;
    for (auto [e,w] : poles) {
      if (kernel == Kernel::log_gaussian) {
        if (x == 0 || std::signbit(e) != std::signbit(x)) continue;
        const double u = (std::log(std::abs(x))-std::log(std::abs(e)))/width;
        sum += w*(std::exp(-u*u)/std::sqrt(pi)/width/std::abs(x));
      } else {
        const double u = (x-e)/width;
        sum += w*(kernel == Kernel::gaussian ? std::exp(-u*u)/std::sqrt(pi)/width
                                            : 1/(1+u*u)/pi/width);
      }
    }
    out.push_back(sum.value());
  }
  return out;
}

} // namespace zeleno
