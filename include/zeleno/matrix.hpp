// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "diagnostics.hpp"
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/QR>

namespace zeleno {

using Matrix = Eigen::MatrixXcd;

namespace detail {
inline void check_matrix(const Matrix &m) {
  require(m.rows() > 0 && m.rows() == m.cols() && m.allFinite(), "Expected a finite nonempty square matrix");
}

inline void check_like(const Matrix &a, const Matrix &b) {
  check_matrix(b);
  require(a.rows() == b.rows(), "Matrix dimensions differ");
}

inline double max_component(const Matrix &m) {
  return std::max(m.real().cwiseAbs().maxCoeff(),m.imag().cwiseAbs().maxCoeff());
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
  double cancellation = 1.;
};

struct MatrixEstimate {
  Matrix value;
  double reciprocal_condition;
  double relative_residual;
  double cancellation;
};

namespace detail {
// A and B have already been checked for shape and finite entries.
inline MatrixDysonResult solve(const Matrix &a, const Matrix &b) {
  Eigen::FullPivLU<Matrix> lu(a);
  if (!lu.isInvertible()) throw std::domain_error("Numerically singular matrix equation");
  Matrix x = lu.solve(b);
  check_matrix(x);
  const double scale = a.stableNorm()*x.stableNorm()+b.stableNorm();
  const double error = (a*x-b).stableNorm(), rcond = lu.rcond();
  if (!std::isfinite(scale) || !std::isfinite(error) || !std::isfinite(rcond))
    throw std::overflow_error("Matrix solve diagnostics overflow");
  return {std::move(x),rcond,scale == 0 ? 0 : error/scale};
}

inline double matrix_cancellation(const Matrix &a, const Matrix &b, const Matrix &value, const Matrix *offset = nullptr) {
  const double norm = value.stableNorm();
  if (norm == 0) return std::numeric_limits<double>::infinity();
  if (!std::isfinite(norm)) throw std::overflow_error("Matrix norm overflow");
  return a.stableNorm()/norm + b.stableNorm()/norm + (offset ? offset->stableNorm()/norm : 0.);
}

// Include the identity in the compensated dot product, before rounding.
inline Matrix identity_minus_product(const Matrix &a, const Matrix &b) {
  Matrix result(a.rows(),a.cols());
  for (Eigen::Index j = 0; j < a.cols(); ++j)
    for (Eigen::Index i = 0; i < a.rows(); ++i) {
      Sum sum;
      if (i == j) sum += 1.;
      for (Eigen::Index k = 0; k < a.cols(); ++k) subtract_product(sum,a(i,k),b(k,j));
      result(i,j) = sum.value();
    }
  return result;
}

// Both the symmetric equation-of-motion estimator and the lattice bath
// are Schur complements. Solve G X = R; L and R are independent inputs.
inline MatrixEstimate schur(const Matrix &g, const Matrix &left, const Matrix &right, const Matrix &composite,
                            const Matrix *offset = nullptr) {
  check_matrix(g);
  check_like(g,left);
  check_like(g,right);
  check_like(g,composite);
  if (offset) check_like(g,*offset);
  const auto solution = solve(g,right);
  const Matrix product = left*solution.value;
  Matrix value(g.rows(),g.cols());
  for (Eigen::Index i = 0; i < value.size(); ++i) {
    Sum sum;
    if (offset) sum += (*offset)(i);
    sum += composite(i);
    sum += -product(i);
    value(i) = sum.value();
  }
  const double factor = matrix_cancellation(composite,product,value,offset);
  return {std::move(value),solution.reciprocal_condition,solution.relative_residual,factor};
}
} // namespace detail

// Solve (1-G0 Sigma) G = G0. This order matters for noncommuting matrices.
inline MatrixDysonResult matrix_dyson(const Matrix &g0, const Matrix &sigma) {
  detail::check_matrix(g0);
  detail::check_like(g0,sigma);
  const Matrix a = detail::identity_minus_product(g0,sigma);
  auto result = detail::solve(a,g0);
  const Matrix identity = Matrix::Identity(g0.rows(),g0.cols());
  result.cancellation = detail::matrix_cancellation(identity,identity-a,a);
  detail::check_formation(result.cancellation);
  return result;
}

// G0 Sigma G = G-G0. Transpose the second equation for a right solve.
inline MatrixEstimate matrix_self_energy(const Matrix &g0, const Matrix &g) {
  detail::check_matrix(g0);
  detail::check_like(g0,g);
  const Matrix difference = g-g0;
  detail::check_matrix(difference);
  const auto x = detail::solve(g0,difference);
  const auto y = detail::solve(g.transpose(),x.value.transpose());
  return {y.value.transpose(),std::min(x.reciprocal_condition,y.reciprocal_condition),
          std::max(x.relative_residual,y.relative_residual),detail::matrix_cancellation(g,g0,difference)};
}

inline MatrixEstimate matrix_improved_self_energy(const Matrix &hartree, const Matrix &g, const Matrix &left,
                                                  const Matrix &right, const Matrix &composite) {
  return detail::schur(g,left,right,composite,&hartree);
}

inline MatrixEstimate matrix_hybridization(const Matrix &zeta, const Matrix &g) {
  detail::check_matrix(g);
  detail::check_like(g,zeta);
  // G Delta = G zeta - I. Scale the coefficient matrix by an exact
  // power of two so that LU pivot comparisons work at either extreme.
  const double scale = detail::max_component(g);
  if (scale == 0.) throw std::domain_error("Numerically singular matrix equation");
  const int e = std::ilogb(scale);
  const auto rescale = [e](Complex v) {
    return Complex(std::scalbn(v.real(),-e),std::scalbn(v.imag(),-e));
  };
  const Matrix near = zeta.unaryExpr([e](Complex v) { return detail::bath_product_term(v,e); });
  const auto result = detail::solve(g.unaryExpr(rescale),-detail::identity_minus_product(g,near));
  Matrix value = result.value.unaryExpr(rescale) + (zeta-near);
  detail::check_matrix(value);
  // Recover G^{-1} only for its norm, without a second solve. Scale
  // first since the inverse or the norms can overflow separately.
  const double unit = std::max({1.,detail::max_component(zeta),detail::max_component(value)});
  const Matrix a = zeta*(1./unit), d = value*(1./unit);
  const double factor = detail::matrix_cancellation(a,a-d,d);
  return {std::move(value),result.reciprocal_condition,result.relative_residual,factor};
}

// Normalized lattice averages: G=<Gk>, L=<Tk Gk>, R=<Gk Tk>, Q=<Tk Gk Tk>.
// The combination is invariant under a constant shift of the hopping.
inline MatrixEstimate matrix_lattice_hybridization(const Matrix &g, const Matrix &left, const Matrix &right,
                                                   const Matrix &second) {
  return detail::schur(g,left,right,second);
}

namespace detail {
template<class Result>
Report solve_report(std::span<const double> omega, std::span<const Result> results,
                    double min_rcond, double max_residual) {
  require(!omega.empty() && omega.size() == results.size() && min_rcond >= 0 && min_rcond <= 1 &&
          max_residual >= 0 && std::isfinite(max_residual), "Invalid conditioning scan or thresholds");
  size_t ill = 0, worst = 0;
  for (size_t j = 0; j < results.size(); ++j) {
    const auto &r = results[j];
    require(std::isfinite(omega[j]) && r.reciprocal_condition >= 0 && std::isfinite(r.reciprocal_condition) &&
            r.relative_residual >= 0 && std::isfinite(r.relative_residual), "Invalid matrix diagnostic sample");
    if (r.reciprocal_condition < results[ill].reciprocal_condition) ill = j;
    if (r.relative_residual > results[worst].relative_residual) worst = j;
  }
  const double condition = results[ill].reciprocal_condition, residual = results[worst].relative_residual;
  const double amplification = condition == 0 ? std::numeric_limits<double>::infinity() : 1./condition;
  return {{"Reciprocal condition",condition < min_rcond ? Status::inconclusive : Status::pass,
           condition,min_rcond,omega[ill],precision_note("Smallest estimated reciprocal condition number",amplification)},
          {"Solve residual",residual > max_residual ? Status::fail : Status::pass,
           residual,max_residual,omega[worst],"Largest scaled residual"}};
}
} // namespace detail

inline Report diagnose_conditioning(std::span<const double> omega, std::span<const MatrixDysonResult> results,
                                    double min_rcond, double max_residual,
                                    double max_cancellation = detail::cancellation_limit) {
  auto report = detail::solve_report(omega,results,min_rcond,max_residual);
  report.push_back(detail::worst_cancellation(omega,results,max_cancellation));
  return report;
}

inline Report diagnose_conditioning(std::span<const double> omega, std::span<const MatrixEstimate> results,
                                    double min_rcond, double max_residual, double max_cancellation) {
  auto report = detail::solve_report(omega,results,min_rcond,max_residual);
  report.push_back(detail::worst_cancellation(omega,results,max_cancellation));
  return report;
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
