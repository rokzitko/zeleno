// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"

namespace zeleno {

struct Jackknife {
  std::vector<Complex> value;
  std::vector<std::vector<Complex>> replicas;
  std::vector<double> error;
};

// Each row contains all measurements in one independent bin. The estimator
// receives their means, and returns a fixed-length vector of observables.
template<class Estimator>
Jackknife jackknife(Estimator estimator, std::span<const std::vector<Complex>> bins) {
  const size_t n = bins.size();
  detail::require(n >= 2 && !bins.front().empty(), "Expected at least two nonempty bins");
  std::vector<detail::Sum> totals(bins.front().size());
  for (const auto &row : bins) {
    detail::require(row.size() == totals.size(), "Inconsistent bin dimensions");
    for (size_t k = 0; k < row.size(); ++k) {
      detail::require(detail::finite(row[k]), "Nonfinite measurement");
      totals[k] += row[k];
    }
  }
  auto evaluate = [&](size_t omit) {
    std::vector<Complex> means(totals.size());
    for (size_t k = 0; k < totals.size(); ++k) {
      auto sum = totals[k];
      // Remove the bin before rounding the compensated sum.
      if (omit < n) sum += -bins[omit][k];
      means[k] = sum.value()/double(omit < n ? n-1 : n);
    }
    std::vector<Complex> out = estimator(means);
    for (auto v : out) detail::require(detail::finite(v), "Nonfinite estimator output");
    return out;
  };
  Jackknife result{evaluate(n),{},{}};
  detail::require(!result.value.empty(), "Empty estimator output");
  result.replicas.reserve(n);
  for (size_t j = 0; j < n; ++j) {
    result.replicas.push_back(evaluate(j));
    detail::require(result.replicas.back().size() == result.value.size(), "Inconsistent estimator dimensions");
  }
  for (size_t k = 0; k < result.value.size(); ++k) {
    const Complex origin = result.replicas[0][k];
    detail::Sum sum;
    for (const auto &row : result.replicas) sum += row[k]-origin;
    const Complex mean = sum.value()/double(n);
    double norm = 0.;
    for (const auto &row : result.replicas) norm = std::hypot(norm,std::abs((row[k]-origin)-mean));
    result.error.push_back(detail::checked(norm*std::sqrt(double(n-1)/n)).real());
  }
  return result;
}

// Split each line between its two neighbors in energy, conserving M0
// and M1. The output is still a discrete measure, not a density.
inline std::vector<Pole> bin_poles(std::span<const Pole> poles, std::span<const double> grid) {
  detail::check_grid(grid);
  std::vector<detail::Sum> sums(grid.size());
  for (auto [e,w] : poles) {
    detail::require(e >= grid.front() && e <= grid.back() && detail::finite(w), "Invalid or out-of-grid pole");
    const size_t j = std::lower_bound(grid.begin(),grid.end(),e)-grid.begin();
    if (e == grid[j]) sums[j] += w;
    else {
      const double h = grid[j]-grid[j-1];
      sums[j-1] += w*((grid[j]-e)/h);
      sums[j] += w*((e-grid[j-1])/h);
    }
  }
  std::vector<Pole> result;
  for (size_t j = 0; j < grid.size(); ++j)
    if (auto w = sums[j].value(); w != 0.) result.push_back({grid[j],w});
  return result;
}

} // namespace zeleno
