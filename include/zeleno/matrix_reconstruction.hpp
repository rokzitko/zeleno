// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "matrix_spectrum.hpp"
#include "reconstruction.hpp"

namespace zeleno {

inline Reconstruction<MatrixSpectrum> reconstruct_matrix_spectrum(const MatrixSpectrum &input,
    std::span<const Matrix> moments, std::span<const double> errors = {}, bool nambu = false,
    double atol = 1e-11, size_t limit = 10000) {
  const auto d = input.dimension();
  auto bands = input.bands();
  std::vector<Matrix> values;
  std::vector<size_t> offsets;
  for (const auto &b : bands) {
    offsets.push_back(values.size());
    values.insert(values.end(),b.density.begin(),b.density.end());
  }
  const size_t n = values.size();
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
  detail::require(!values.empty(),"Reconstruction needs at least one band or pole");
  std::vector<size_t> partner(values.size(),values.size());
  if (nambu) {
    detail::require(d%2 == 0 && (errors.empty() || errors.size() == values.size()), "Invalid Nambu inputs");
    const auto matches = [&](size_t i, size_t j) { return errors.empty() || errors[i] == errors[j]; };
    for (size_t i = 0; i < bands.size(); ++i) {
      if (partner[offsets[i]] != values.size()) continue;
      const auto &a = bands[i];
      for (size_t j = i; j < bands.size(); ++j) {
        const auto &b = bands[j];
        if (partner[offsets[j]] != values.size() || a.grid.size() != b.grid.size() ||
            a.left_power != b.right_power || a.right_power != b.left_power ||
            a.left_log != b.right_log || a.right_log != b.left_log ||
            a.window.first != -b.window.second || a.window.second != -b.window.first) continue;
        const size_t last = b.grid.size()-1;
        size_t k = 0;
        while (k <= last && a.grid[k] == -b.grid[last-k] && matches(offsets[i]+k,offsets[j]+last-k)) ++k;
        if (k <= last) continue;
        for (k = 0; k <= last; ++k) {
          partner[offsets[i]+k] = offsets[j]+last-k;
          partner[offsets[j]+last-k] = offsets[i]+k;
        }
        break;
      }
      detail::require(partner[offsets[i]] != values.size(),"Nambu bands and uncertainties must be reflection paired");
    }
    for (size_t i = n; i < values.size(); ++i) {
      if (partner[i] != values.size()) continue;
      for (size_t j = values.size(); j-- > i;)
        if (partner[j] == values.size() && levels[i-n] == -levels[j-n] && matches(i,j)) {
          partner[i] = j;
          partner[j] = i;
          break;
        }
      detail::require(partner[i] != values.size(),"Nambu poles and uncertainties must be reflection paired");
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
      const auto j = nambu ? partner[i] : i;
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
  const auto steps = detail::reconstruct(bands,levels,values,moments,errors,atol,limit,project,norm,
    [](const Matrix &m) { return detail::gap_eigen(m,Eigen::EigenvaluesOnly).eigenvalues().minCoeff(); },
    [](const Matrix &a, const Matrix &b) { return (a.conjugate().cwiseProduct(b)).sum().real(); },
    [](const Matrix &m) { return m.trace().real(); });
  for (size_t i = 0; i < poles.size(); ++i) poles[i].weight = values[n+i];
  size_t index = 0;
  for (auto &b : bands) for (auto &v : b.density) v = std::move(values[index++]);
  auto out = MatrixSpectrum::from_bands(std::move(bands),std::move(poles));
  return detail::reconstruction_report(input,std::move(out),steps,moments,errors,atol,norm);
}

} // namespace zeleno
