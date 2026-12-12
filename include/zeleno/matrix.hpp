// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/QR>

namespace zeleno {

using Matrix = Eigen::MatrixXcd;

namespace detail {
inline void check_matrix(const Matrix &m) {
  require(m.rows() > 0 && m.rows() == m.cols() && m.allFinite(), "Expected a finite nonempty square matrix");
}
} // namespace detail

// For retarded samples: Gamma = -(F-F^dagger)/(2i).
inline Matrix damping(const Matrix &f) {
  detail::check_matrix(f);
  return Complex(0,0.5)*f - Complex(0,0.5)*f.adjoint();
}

struct Projection {
  Matrix value;
  double minimum_eigenvalue;
  double correction_norm;
};

inline Projection project_damping(const Matrix &f, double floor = 0) {
  detail::require(floor >= 0 && std::isfinite(floor), "Invalid damping floor");
  Eigen::SelfAdjointEigenSolver<Matrix> eigen(damping(f));
  if (eigen.info() != Eigen::Success) throw std::runtime_error("Damping eigensystem failed");
  const double minimum = eigen.eigenvalues().minCoeff();
  if (minimum >= floor) return {f, minimum, 0};
  const Eigen::VectorXd shift = (floor-eigen.eigenvalues().array()).max(0.0);
  const Matrix correction = eigen.eigenvectors()*shift.asDiagonal()*eigen.eigenvectors().adjoint();
  Matrix value = f - Complex(0,1)*correction;
  detail::check_matrix(value);
  return {value, minimum, shift.stableNorm()};
}

struct MatrixDysonResult {
  Matrix value;
  double reciprocal_condition;
  double relative_residual;
};

// Solve (1-G0 Sigma) G = G0. This order matters for noncommuting matrices.
inline MatrixDysonResult matrix_dyson(const Matrix &g0, const Matrix &sigma) {
  detail::check_matrix(g0);
  detail::check_matrix(sigma);
  detail::require(g0.rows() == sigma.rows(), "Dyson matrix dimensions differ");
  const Matrix a = Matrix::Identity(g0.rows(),g0.cols()) - g0*sigma;
  detail::check_matrix(a);
  Eigen::FullPivLU<Matrix> lu(a);
  if (!lu.isInvertible()) throw std::domain_error("Numerically singular Dyson equation");
  Matrix g = lu.solve(g0);
  detail::check_matrix(g);
  const double scale = a.stableNorm()*g.stableNorm()+g0.stableNorm();
  const double error = (a*g-g0).stableNorm();
  if (!std::isfinite(scale) || !std::isfinite(error)) throw std::overflow_error("Dyson residual overflow");
  return {std::move(g), lu.rcond(), scale == 0 ? 0 : error/scale};
}

// Particle components first, then holes; U = diag(1, exp(i phase)).
inline Matrix nambu_rotate(const Matrix &f, double phase) {
  detail::check_matrix(f);
  detail::require(f.rows()%2 == 0 && std::isfinite(phase), "Invalid Nambu dimension or phase");
  const auto n = f.rows()/2;
  Matrix result = f;
  result.topRightCorner(n,n) *= std::polar(1.,-phase);
  result.bottomLeftCorner(n,n) *= std::polar(1.,phase);
  return result;
}

struct TailFit {
  std::vector<Complex> moments;
  double rms_residual;
};

// Fit y(z) - constant = sum_k M_k / z^(k+1) on the supplied frequency window.
inline TailFit fit_tail(std::span<const Complex> z, std::span<const Complex> values, unsigned count,
                        Complex constant = 0) {
  detail::require(count > 0 && count <= 32 && z.size() >= count && z.size() == values.size() &&
                  detail::finite(constant), "Invalid tail fit dimensions or constant");
  double scale = std::numeric_limits<double>::infinity();
  for (auto v : z) {
    detail::require(v != 0. && std::isfinite(std::abs(v)), "Invalid tail frequency");
    scale = std::min(scale,std::abs(v));
  }
  Matrix design(z.size(),count);
  Eigen::VectorXcd y(z.size());
  for (size_t j = 0; j < z.size(); ++j) {
    y(j) = detail::checked(values[j]-constant);
    Complex term = 1.;
    for (unsigned k = 0; k < count; ++k) {
      term *= scale/z[j];
      design(j,k) = term;
    }
  }
  Eigen::ColPivHouseholderQR<Matrix> qr(design);
  if (qr.rank() < count) throw std::domain_error("Rank-deficient high-frequency fit");
  const Eigen::VectorXcd c = qr.solve(y);
  TailFit fit{{}, (design*c-y).stableNorm()/std::sqrt(double(z.size()))};
  for (unsigned k = 0; k < count; ++k)
    fit.moments.push_back(detail::checked(c(k)*std::pow(scale,int(k+1))));
  return fit;
}

} // namespace zeleno
