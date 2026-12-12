// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "bath.hpp"
#include "matrix.hpp"

namespace zeleno {

struct MatrixPole {
  double energy;
  Matrix weight;
};

// Linear interpolation uses the same convex coefficients in any orbital
// basis. General correlators need not be positive or even Hermitian.
class MatrixSpectrum {
  std::vector<double> x_;
  std::vector<Matrix> density_;
  std::vector<MatrixPole> poles_;

  template<class F>
  Matrix apply(const F &f) const {
    Matrix result(dimension(),dimension());
    for (Eigen::Index j = 0; j < dimension(); ++j)
      for (Eigen::Index i = 0; i < dimension(); ++i)
        result(i,j) = f(element(i,j));
    return result;
  }

public:
  explicit MatrixSpectrum(std::vector<double> x = {}, std::vector<Matrix> density = {},
                          std::vector<MatrixPole> poles = {})
      : x_(std::move(x)), density_(std::move(density)), poles_(std::move(poles)) {
    detail::require(x_.size() == density_.size(), "Mesh and matrix density lengths differ");
    if (!x_.empty()) detail::check_grid(x_);
    detail::require(!density_.empty() || !poles_.empty(), "Cannot infer dimension of an empty matrix spectrum");
    const Matrix &first = density_.empty() ? poles_.front().weight : density_.front();
    for (const auto &a : density_) detail::check_like(first,a);
    for (const auto &p : poles_) {
      detail::require(std::isfinite(p.energy), "Nonfinite matrix pole energy");
      detail::check_like(first,p.weight);
    }
  }
  const auto &grid() const { return x_; }
  const auto &density() const { return density_; }
  const auto &poles() const { return poles_; }
  Eigen::Index dimension() const { return density_.empty() ? poles_.front().weight.rows() : density_.front().rows(); }

  Spectrum element(Eigen::Index i, Eigen::Index j) const {
    detail::require(i >= 0 && i < dimension() && j >= 0 && j < dimension(), "Matrix spectrum index out of range");
    std::vector<Complex> y;
    std::vector<Pole> p;
    y.reserve(density_.size());
    p.reserve(poles_.size());
    for (const auto &a : density_) y.push_back(a(i,j));
    for (const auto &level : poles_) p.push_back({level.energy,level.weight(i,j)});
    return Spectrum(x_,std::move(y),std::move(p));
  }

  Matrix continuum(double e) const {
    detail::require(std::isfinite(e), "Nonfinite interpolation argument");
    if (x_.empty() || e < x_.front() || e > x_.back()) return Matrix::Zero(dimension(),dimension());
    const size_t j = std::lower_bound(x_.begin(),x_.end(),e)-x_.begin();
    if (x_[j] == e) return density_[j];
    const double t = (e-x_[j-1])/(x_[j]-x_[j-1]);
    return (1-t)*density_[j-1]+t*density_[j];
  }

  Matrix operator()(Complex z) const { return apply([=](const Spectrum &s) { return s(z); }); }
  Matrix moment(unsigned n) const { return moment_about(n,0.); }
  Matrix moment_about(unsigned n, double origin) const {
    return apply([=](const Spectrum &s) { return s.moment_about(n,origin); });
  }
  Matrix occupation(double temperature, double atol = 1e-11) const {
    return apply([=](const Spectrum &s) { return s.occupation(temperature,atol); });
  }
  Matrix imaginary_time(double tau, double beta, double atol = 1e-11) const {
    return apply([=](const Spectrum &s) { return s.imaginary_time(tau,beta,atol); });
  }
};

namespace detail {
inline Matrix hermitian_part(const Matrix &a) { return 0.5*a+0.5*a.adjoint(); }

inline Eigen::SelfAdjointEigenSolver<Matrix> gap_eigen(const Matrix &a, int options = Eigen::ComputeEigenvectors) {
  check_matrix(a);
  Eigen::SelfAdjointEigenSolver<Matrix> eigen(hermitian_part(a),options);
  if (eigen.info() != Eigen::Success || !eigen.eigenvalues().allFinite())
    throw std::runtime_error("Matrix gap eigensystem failed");
  return eigen;
}

// Work with the original G throughout. Normalizing the measure by
// M0^(-1/2) on both sides multiplies the inverse by M0^(1/2) on both sides.
inline Matrix bath_mass_root(const MatrixSpectrum &s, double tolerance, double roundoff) {
  require(tolerance >= 0 && std::isfinite(tolerance), "Invalid normalization tolerance");
  const auto check = [=](const Matrix &a) {
    const double norm = a.stableNorm();
    require(std::isfinite(norm) && (a-a.adjoint()).stableNorm() <= roundoff*norm,
            "Matrix spectral weights must be Hermitian");
    require(gap_eigen(a,Eigen::EigenvaluesOnly).eigenvalues().minCoeff() >= -roundoff*norm,
            "Matrix spectral weights must be positive semidefinite");
  };
  for (const auto &a : s.density()) check(a);
  for (const auto &p : s.poles()) check(p.weight);
  const auto mass = gap_eigen(s.moment(0));
  require(mass.eigenvalues().minCoeff() > roundoff && (mass.eigenvalues().array()-1.).abs().maxCoeff() <= tolerance,
          "Matrix spectrum must have unit mass in every channel");
  return mass.operatorSqrt();
}

// The singular part at an endpoint can have deficient rank. Its range
// counts the diverging eigenvalues; the finite ones live on the kernel.
struct MatrixGapValue {
  Matrix g, slope, divergent;
  double scale, slope_scale;
};

inline MatrixGapValue matrix_gap_value(const MatrixSpectrum &s, double lower, GapPoint point,
                                       const Matrix *basis = nullptr) {
  const auto n = basis ? basis->cols() : s.dimension();
  MatrixGapValue out{Matrix(n,n),basis ? Matrix(n,n) : Matrix(),Matrix::Zero(n,n),0.,0.};
  std::vector<Sum> g(n*n), slope(n*n);
  const auto divergent = [&](const Matrix &a) {
    if (basis) throw std::runtime_error("Matrix bath zero on a support edge");
    const double norm = a.stableNorm();
    if (norm > 0) out.divergent += a/norm;
  };
  const auto add = [&](const Matrix &weight, double factor, double derivative) {
    // At a zero, compress each spectral factor BEFORE accumulating G and
    // -G'. A nearby pole in an orthogonal channel can swamp the derivative.
    Matrix projected;
    if (basis) {
      const auto eig = gap_eigen(weight);
      const double cutoff = 8*s.dimension()*std::numeric_limits<double>::epsilon()*weight.stableNorm();
      const auto rank = (eig.eigenvalues().array() > cutoff).count();
      if (!rank) return;
      const Matrix b = basis->adjoint()*eig.eigenvectors().rightCols(rank);
      projected = b*eig.eigenvalues().tail(rank).asDiagonal()*b.adjoint();
    }
    const Matrix &a = basis ? projected : weight;
    const double norm = a.stableNorm();
    out.scale += std::abs(factor)*norm;
    out.slope_scale += derivative*norm;
    for (Eigen::Index i = 0; i < a.size(); ++i) {
      g[i] += factor*a(i);
      if (basis) slope[i] += derivative*a(i);
    }
  };
  for (const auto &p : s.poles()) {
    if (p.weight.isZero(0.)) continue;
    const double d = point.distance(p.energy);
    if (d == 0.) divergent(p.weight);
    else add(p.weight,1/d,(1/d)/d);
  }
  const auto &x = s.grid();
  const auto &y = s.density();
  for (size_t j = 1; j < x.size(); ++j) {
    if (y[j-1].isZero(0.) && y[j].isZero(0.)) continue;
    const bool left = x[j] <= lower;
    const double sign = left ? 1. : -1., h = x[j]-x[j-1];
    const double d = sign*point.distance(left ? x[j] : x[j-1]);
    const Matrix &near = left ? y[j] : y[j-1], &far = left ? y[j-1] : y[j];
    if (d == 0.) {
      // The constant and logarithmic terms proportional to near vanish
      // after compression onto the kernel of the divergent weights.
      divergent(near);
      add(far,sign,0.);
    } else {
      const auto a = gap_panel(d,h,1.,0.,0.,0.), b = gap_panel(d,h,0.,1.,0.,0.);
      add(near,sign*a.g,a.minus_derivative);
      add(far,sign*b.g,b.minus_derivative);
    }
  }
  for (Eigen::Index i = 0; i < n*n; ++i) {
    out.g(i) = g[i].value();
    if (basis) out.slope(i) = slope[i].value();
  }
  return out;
}

inline Eigen::Index negative_at_edge(const MatrixGapValue &v, bool right, double roundoff) {
  const auto singular = gap_eigen(v.divergent);
  const auto rank = (singular.eigenvalues().array() > (roundoff/8)*v.divergent.stableNorm()).count();
  const auto nullity = v.g.rows()-rank;
  if (!nullity) return right ? rank : 0;
  const auto u = singular.eigenvectors().leftCols(nullity);
  const auto finite = gap_eigen(u.adjoint()*v.g*u,Eigen::EigenvaluesOnly);
  if (finite.eigenvalues().cwiseAbs().minCoeff() <= roundoff*v.scale)
    throw std::runtime_error("Unresolved matrix Green function sign at a gap boundary");
  return (right ? rank : 0)+(finite.eigenvalues().array() < 0.).count();
}
} // namespace detail

// Each ordered eigenvalue decreases across a gap. A multiple zero gives
// one residue, with the derivative inverted only on the common null space.
inline std::vector<MatrixPole> matrix_bath_poles(const MatrixSpectrum &s,
    std::optional<std::pair<double,double>> gap = {}, double normalization_tolerance = 1e-10) {
  const double roundoff = 64*s.dimension()*std::numeric_limits<double>::epsilon();
  const Matrix mass_root = detail::bath_mass_root(s,normalization_tolerance,roundoff);
  std::vector<std::pair<double,double>> support;
  for (const auto &p : s.poles()) if (!p.weight.isZero(0.)) support.emplace_back(p.energy,p.energy);
  for (size_t j = 1; j < s.grid().size(); ++j)
    if (!s.density()[j-1].isZero(0.) || !s.density()[j].isZero(0.))
      support.emplace_back(s.grid()[j-1],s.grid()[j]);

  std::vector<MatrixPole> result;
  const auto search = [&](double lower, double upper) {
    detail::require(lower < upper && std::isfinite(upper-lower), "Invalid matrix gap bounds");
    const auto evaluate = [&](detail::GapPoint p) { return detail::matrix_gap_value(s,lower,p); };
    auto i = detail::negative_at_edge(evaluate(lower),false,roundoff);
    const auto end = detail::negative_at_edge(evaluate(upper),true,roundoff);
    if (i > end) throw std::runtime_error("Inconsistent matrix gap inertia");
    while (i < end) {
      // For a candidate common kernel [i,j], minimize the largest
      // absolute eigenvalue by balancing the two extreme eigenvalues.
      // This remains symmetric when the crossing slopes differ greatly.
      detail::GapPoint point(lower);
      Matrix u;
      for (auto j = i; j < end; ++j) {
        const auto candidate = detail::gap_zero(lower,upper,[&](detail::GapPoint p) {
          const auto e = detail::gap_eigen(evaluate(p).g,Eigen::EigenvaluesOnly);
          return 0.5*e.eigenvalues()(i)+0.5*e.eigenvalues()(j);
        });
        const auto v = evaluate(candidate);
        const auto e = detail::gap_eigen(v.g);
        const double tol = roundoff*v.scale;
        if (e.eigenvalues()(i) < -tol || e.eigenvalues()(j) > tol) break;
        if (j > i) {
          // A large spectator eigenvalue must not set the resolution of
          // a much smaller candidate multiplet. Recheck in its own span.
          const Matrix span = e.eigenvectors().middleCols(i,j-i+1);
          const auto block = detail::matrix_gap_value(s,lower,candidate,&span);
          if (detail::gap_eigen(block.g,Eigen::EigenvaluesOnly).eigenvalues().cwiseAbs().maxCoeff()
              > roundoff*block.scale) break;
        }
        point = candidate;
        u = e.eigenvectors().middleCols(i,j-i+1);
      }
      if (!u.cols()) throw std::runtime_error("Unresolved matrix zero multiplicity");
      auto projected = detail::matrix_gap_value(s,lower,point,&u);
      if (u.cols() == 1) {
        // One Newton correction using the projected spectral sum, which
        // can resolve a small eigenvalue better than the full eigensystem.
        const double shift = projected.g(0,0).real()/projected.slope(0,0).real();
        if (!(std::abs(shift) < std::min(point.energy-lower,upper-point.energy)/2))
          throw std::runtime_error("Unresolved matrix bath pole displacement");
        point = detail::GapPoint(point.energy,point.low+shift);
        if (!(point.energy > lower && point.energy < upper))
          throw std::runtime_error("Matrix bath pole unresolved at double precision");
        // The zero mode itself can rotate rapidly near a different level.
        u = detail::gap_eigen(evaluate(point).g).eigenvectors().col(i);
        projected = detail::matrix_gap_value(s,lower,point,&u);
      }
      const auto slope = detail::gap_eigen(projected.slope);
      if (slope.eigenvalues().minCoeff() <= roundoff*projected.slope_scale)
        throw std::runtime_error("Unresolved derivative on the matrix null space");
      const Matrix factor = mass_root*u*slope.operatorInverseSqrt();
      Matrix weight = factor*factor.adjoint();
      detail::check_matrix(weight);
      if (!result.empty() && point.energy <= result.back().energy)
        throw std::runtime_error("Unresolved matrix bath pole separation");
      result.push_back({point.energy,std::move(weight)});
      i += u.cols();
    }
  };
  if (gap) {
    const auto [lower,upper] = *gap;
    for (const auto &[a,b] : support)
      detail::require(b <= lower || a >= upper, "Matrix spectral weight inside the gap");
    search(lower,upper);
  } else {
    detail::each_gap(std::move(support),search);
  }
  return result;
}

} // namespace zeleno
