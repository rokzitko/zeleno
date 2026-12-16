// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "causality.hpp"
#include "matrix_gf.hpp"

namespace zeleno {
// A declared unitary symmetry in a fixed orbital basis, including spin
// exchange if both spin components are represented in one block.
inline Finding matrix_check_symmetry(std::span<const double> omega, std::span<const Matrix> values,
                                     const Matrix &unitary, double atol = 1e-10) {
  const auto d = detail::check_data(values,{},atol);
  detail::require(omega.size() == values.size() && size_t(unitary.rows()) == d && size_t(unitary.cols()) == d &&
                  unitary.allFinite() && (unitary.adjoint()*unitary-Matrix::Identity(d,d)).norm()
                  <= 128*d*std::numeric_limits<double>::epsilon(),"Invalid mesh or nonunitary symmetry");
  double worst = 0., where = omega.front();
  for (size_t j = 0; j < omega.size(); ++j) {
    detail::require(std::isfinite(omega[j]),"Nonfinite symmetry frequency");
    const double r = detail::checked((unitary*values[j]-values[j]*unitary).stableNorm()).real();
    if (r > worst) { worst = r; where = omega[j]; }
  }
  return {"Unitary symmetry",worst > atol ? Status::fail : Status::pass,worst,0.,where,
          "Largest Frobenius norm of the commutator"};
}

inline Finding matrix_check_causality(std::span<const Complex> points, std::span<const Matrix> values,
                                      std::span<const double> errors = {}, double atol = 0.) {
  return detail::pick_test(points,values,errors,atol);
}
inline Report matrix_check_moments(std::span<const Matrix> moments, std::optional<Interval> support = {},
                                   std::span<const double> errors = {}, double atol = 0.) {
  return detail::moment_tests(moments,support,errors,atol);
}
inline Report matrix_check_joint(std::span<const Complex> points, std::span<const Matrix> values,
                                 std::span<const Matrix> moments, std::optional<Interval> support = {},
                                 std::span<const double> errors = {}, std::span<const double> moment_errors = {},
                                 double atol = 0.) {
  return detail::joint_tests(points,values,moments,support,errors,moment_errors,atol);
}
inline Report matrix_check_samples(const MatrixGF &g, std::span<const Complex> points, std::span<const Matrix> values,
                                   std::span<const double> errors = {}, double atol = 1e-10) {
  return detail::sample_tests(g,points,values,errors,atol);
}
} // namespace zeleno
