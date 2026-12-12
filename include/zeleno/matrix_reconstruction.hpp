// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "matrix_spectrum.hpp"
#include "reconstruction.hpp"

namespace zeleno {

inline Reconstruction<MatrixSpectrum> reconstruct_matrix_spectrum(const MatrixSpectrum &input,
    std::span<const Matrix> moments, std::span<const double> errors = {}, bool nambu = false,
    double atol = 1e-11, size_t limit = 10000) {
  const auto d = input.dimension();
  const size_t n = input.grid().size();
  auto values = input.density();
  auto poles = input.poles();
  std::vector<double> levels;
  for (const auto &p : poles) {
    levels.push_back(p.energy);
    values.push_back(p.weight);
  }
  const auto conjugate = [d](const Matrix &a) {
    Matrix b(d,d);
    for (Eigen::Index i = 0; i < d; ++i)
      for (Eigen::Index j = 0; j < d; ++j) b(i,j) = a((j+d/2)%d,(i+d/2)%d);
    return b;
  };
  const auto partner = [&](size_t i) { return i < n ? n-1-i : n+values.size()-1-i; };
  if (nambu) {
    detail::require(d%2 == 0 && (errors.empty() || errors.size() == values.size()), "Invalid Nambu inputs");
    for (size_t i = 0; i < values.size(); ++i) {
      const size_t j = partner(i);
      const auto energy = [&](size_t k) { return k < n ? input.grid()[k] : levels[k-n]; };
      detail::require(energy(i) == -energy(j) && (errors.empty() || errors[i] == errors[j]),
                      "Nambu knots, poles and uncertainties must be reflection paired");
    }
  }
  const double eps = 64*d*std::numeric_limits<double>::epsilon();
  for (size_t k = 0; k < moments.size(); ++k) {
    const Matrix &m = moments[k];
    detail::check_like(values.front(),m);
    detail::require((m-m.adjoint()).stableNorm() <= eps*m.stableNorm(), "Expected Hermitian moments");
    if (nambu) detail::require((m-(k%2 ? -1. : 1.)*conjugate(m)).stableNorm() <= eps*m.stableNorm(),
                               "Incompatible Nambu moment parity");
  }
  auto project = [&](std::vector<Matrix> &v) {
    for (size_t i = 0; i < v.size(); ++i) {
      const auto j = nambu ? partner(i) : i;
      if (j < i) continue;
      Matrix a = detail::hermitian_part(v[i]);
      if (nambu) a = .5*a+.5*conjugate(detail::hermitian_part(v[j]));
      const auto eigen = detail::gap_eigen(a);
      v[i] = eigen.eigenvectors()*eigen.eigenvalues().cwiseMax(0.).asDiagonal()*eigen.eigenvectors().adjoint();
      v[i] = detail::hermitian_part(v[i]);
      if (i != j) v[j] = conjugate(v[i]);
    }
  };
  const auto norm = [](const Matrix &m) { return m.stableNorm(); };
  const auto steps = detail::reconstruct(input.grid(),levels,values,moments,errors,atol,limit,project,norm,
    [](const Matrix &m) { return detail::gap_eigen(m,Eigen::EigenvaluesOnly).eigenvalues().minCoeff(); },
    [](const Matrix &a, const Matrix &b) { return (a.conjugate().cwiseProduct(b)).sum().real(); },
    [](const Matrix &m) { return m.trace().real(); });
  for (size_t i = 0; i < poles.size(); ++i) poles[i].weight = values[n+i];
  values.resize(n);
  MatrixSpectrum out(input.grid(),std::move(values),std::move(poles));
  return detail::reconstruction_report(input,std::move(out),steps,moments,errors,atol,norm);
}

} // namespace zeleno
