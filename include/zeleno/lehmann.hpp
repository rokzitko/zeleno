// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"

namespace zeleno {

using OperatorTable = std::vector<std::vector<Complex>>;

struct LehmannResult {
  Spectrum spectrum;
  Complex static_weight;
};

namespace detail {
inline void check_operator(const OperatorTable &a, size_t n) {
  require(a.size() == n,"Wrong number of operator rows");
  for (const auto &row : a) {
    require(row.size() == n,"Operator must be square in the energy eigenbasis");
    for (auto v : row) require(finite(v),"Nonfinite operator element");
  }
}

// For bosons the missing equal-energy block is a static correlation, not
// a delta function of the retarded commutator. Include off-diagonal entries
// within each degenerate subspace, independently of the chosen eigenbasis.
template<class F>
void each_transition(std::span<const double> e, double beta, Statistics statistics, F emit) {
  require(!e.empty() && beta >= 0,"Expected energies and nonnegative beta");
  for (auto v : e) require(std::isfinite(v),"Nonfinite eigenenergy");
  const double ground = *std::min_element(e.begin(),e.end());
  std::vector<double> p;
  Sum partition;
  for (auto v : e) {
    p.push_back(v == ground || beta == 0 ? 1. : std::exp(-beta*(v-ground)));
    partition += p.back();
  }
  const double z = partition.value().real();
  for (auto &v : p) v /= z;
  for (size_t m = 0; m < e.size(); ++m) {
    for (size_t n = 0; n < e.size(); ++n) {
      if (p[m] == 0 && p[n] == 0) continue;
      const double omega = e[n]-e[m];
      require(std::isfinite(omega),"Unrepresentable transition energy");
      const bool bose = statistics == Statistics::boson;
      double w = p[m]+p[n];
      if (bose) {
        if (omega == 0) w = p[m];
        else if (omega > 0) w = -p[m]*std::expm1(-beta*omega);
        else w = p[n]*std::expm1(beta*omega);
      }
      if (w != 0) emit(m,n,omega,w,bose && omega == 0);
    }
  }
}
} // namespace detail

inline LehmannResult lehmann(std::span<const double> energies, const OperatorTable &a, const OperatorTable &b,
                             double beta, Statistics statistics = Statistics::fermion) {
  detail::check_operator(a,energies.size());
  detail::check_operator(b,energies.size());
  std::vector<Pole> lines;
  detail::Sum elastic;
  detail::each_transition(energies,beta,statistics,[&](size_t m, size_t n, double e, double p, bool stat) {
    const Complex w = p*(a[m][n]*std::conj(b[m][n]));
    if (stat) elastic += w;
    else if (w != 0.) lines.push_back({e,w});
  });
  return {Spectrum::from_poles(std::move(lines)).merge_poles(),elastic.value()};
}

inline LehmannResult lehmann(std::span<const double> energies, const OperatorTable &a, double beta,
                             Statistics statistics = Statistics::fermion) {
  return lehmann(energies,a,a,beta,statistics);
}

} // namespace zeleno
