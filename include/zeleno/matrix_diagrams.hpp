// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "diagrams.hpp"
#include "matrix_lehmann.hpp"

namespace zeleno {
namespace detail {

// Each column of V labels one ordered tuple of incoming orbitals. Keep
// independently factored thresholds separate when lifting the scalar terms.
struct Contraction {
  const Matrix &v;
  std::vector<MatrixBand> bands;
  std::vector<MatrixPole> poles;
  Matrix elastic;

  Contraction(const Matrix &vertex, Eigen::Index columns) : v(vertex), elastic(Matrix::Zero(v.rows(),v.rows())) {
    require(v.rows() && v.cols() == columns && v.allFinite(),"Invalid vertex dimensions or coefficients");
  }
  void add(Eigen::Index i, Eigen::Index j, const Spectrum &s, Complex stat = 0.) {
    const Matrix m = v.col(i)*v.col(j).adjoint();
    elastic += stat*m;
    for (auto p : s.poles()) poles.push_back({p.energy,p.weight*m});
    for (const auto &b : s.bands()) {
      std::vector<Matrix> y;
      for (auto t : b.density) y.push_back(t*m);
      bands.emplace_back(b.grid,std::move(y),b.left_power,b.right_power,b.window,b.left_log,b.right_log);
    }
  }
  MatrixSpectrum result() {
    return MatrixSpectrum::from_bands(std::move(bands),std::move(poles),v.rows()).merge_poles();
  }
};

inline MatrixLehmannResult matrix_pair(const MatrixSpectrum &a, const MatrixSpectrum &b, const Matrix &vertex,
                                       double t, bool ph, Accuracy tol) {
  const auto n = b.dimension();
  Contraction c(vertex,a.dimension()*n);
  require(t >= 0 && std::isfinite(t),"Invalid temperature");
  for (Eigen::Index i = 0; i < vertex.cols(); ++i) if (!vertex.col(i).isZero(0.))
    for (Eigen::Index j = 0; j < vertex.cols(); ++j) if (!vertex.col(j).isZero(0.)) {
      const auto x = ph ? a.element(j/n,i/n) : a.element(i/n,j/n);
      const auto term = pair_diagram(x,b.element(i%n,j%n),t,ph,tol);
      c.add(i,j,term.spectrum,term.static_weight);
    }
  return {c.result(),std::move(c.elastic)};
}
} // namespace detail

inline MatrixLehmannResult matrix_particle_hole(const MatrixSpectrum &a, const MatrixSpectrum &b,
    const Matrix &vertex, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  return detail::matrix_pair(a,b,vertex,temperature,true,{atol,rtol,max_points});
}

inline MatrixLehmannResult matrix_particle_pair(const MatrixSpectrum &a, const MatrixSpectrum &b,
    const Matrix &vertex, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  return detail::matrix_pair(a,b,vertex,temperature,false,{atol,rtol,max_points});
}

inline MatrixSpectrum matrix_second_order(const MatrixSpectrum &a, const MatrixSpectrum &b, const MatrixSpectrum &c,
    const Matrix &vertex, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  const auto n = c.dimension(), m = b.dimension(), h = m*n;
  detail::Contraction out(vertex,a.dimension()*h);
  detail::require(temperature >= 0 && std::isfinite(temperature),"Invalid temperature");
  const detail::Accuracy tol(atol,rtol,max_points);
  for (Eigen::Index i = 0; i < vertex.cols(); ++i) if (!vertex.col(i).isZero(0.))
    for (Eigen::Index j = 0; j < vertex.cols(); ++j) if (!vertex.col(j).isZero(0.))
      out.add(i,j,second_order(a.element(i/h,j/h),b.element(i/n%m,j/n%m),c.element(j%n,i%n),
                               1.,temperature,tol.atol,tol.rtol,tol.limit));
  return out.result();
}

inline MatrixSpectrum matrix_fermion_boson(const MatrixSpectrum &a, const MatrixSpectrum &b,
    const Matrix &vertex, double temperature, const std::optional<Matrix> &static_weight = {},
    double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) {
  const auto n = b.dimension();
  detail::Contraction out(vertex,a.dimension()*n);
  detail::require(temperature >= 0 && std::isfinite(temperature),"Invalid temperature");
  if (static_weight) detail::check_like(Matrix::Zero(n,n),*static_weight);
  const detail::Accuracy tol(atol,rtol,max_points);
  for (Eigen::Index i = 0; i < vertex.cols(); ++i) if (!vertex.col(i).isZero(0.))
    for (Eigen::Index j = 0; j < vertex.cols(); ++j) if (!vertex.col(j).isZero(0.))
      out.add(i,j,fermion_boson(a.element(i/n,j/n),b.element(i%n,j%n),temperature,
                                static_weight ? (*static_weight)(i%n,j%n) : Complex{},tol.atol,tol.rtol,tol.limit));
  return out.result();
}
} // namespace zeleno
