// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "lehmann.hpp"
#include "matrix_spectrum.hpp"

namespace zeleno {

struct MatrixLehmannResult {
  MatrixSpectrum spectrum;
  Matrix static_weight;
};

inline MatrixLehmannResult matrix_lehmann(std::span<const double> energies, std::span<const Matrix> operators,
                                          double beta, Statistics statistics = Statistics::fermion) {
  const Eigen::Index d = operators.size();
  detail::require(d > 0,"Expected at least one operator");
  for (const auto &a : operators) {
    detail::check_matrix(a);
    detail::require(size_t(a.rows()) == energies.size(),"Operator dimension differs from energy count");
  }
  std::vector<MatrixPole> lines;
  Matrix elastic = Matrix::Zero(d,d);
  std::vector<detail::Sum> sums(elastic.size());
  Eigen::VectorXcd u(d);
  detail::each_transition(energies,beta,statistics,[&](size_t m, size_t n, double e, double p, bool stat) {
    for (Eigen::Index i = 0; i < d; ++i) u(i) = operators[i](m,n);
    if (u.isZero(0.)) return;
    Matrix w = p*(u*u.adjoint());
    if (stat) {
      for (Eigen::Index j = 0; j < w.size(); ++j) sums[j] += w(j);
    } else lines.push_back({e,std::move(w)});
  });
  for (Eigen::Index j = 0; j < elastic.size(); ++j) elastic(j) = sums[j].value();
  return {MatrixSpectrum::from_bands({},std::move(lines),d).merge_poles(),std::move(elastic)};
}

} // namespace zeleno
