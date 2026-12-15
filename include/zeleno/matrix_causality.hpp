// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "causality.hpp"
#include "matrix_gf.hpp"

namespace zeleno {
inline Finding matrix_check_causality(std::span<const Complex> points, std::span<const Matrix> values,
                                      std::span<const double> errors = {}, double atol = 0.) {
  return detail::pick_test(points,values,errors,atol);
}
inline Report matrix_check_moments(std::span<const Matrix> moments, std::optional<Interval> support = {},
                                   std::span<const double> errors = {}, double atol = 0.) {
  return detail::moment_tests(moments,support,errors,atol);
}
inline Report matrix_check_samples(const MatrixGF &g, std::span<const Complex> points, std::span<const Matrix> values,
                                   std::span<const double> errors = {}, double atol = 1e-10) {
  return detail::sample_tests(g,points,values,errors,atol);
}
} // namespace zeleno
