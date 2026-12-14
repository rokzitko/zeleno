// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "gf.hpp"
#include "matrix_spectrum.hpp"

namespace zeleno {

namespace detail {
template<> struct GFOperations<MatrixSpectrum> {
  using Value = Matrix;
  using BandType = MatrixBand;
  static int dimension(const MatrixSpectrum &s) { return int(s.dimension()); }
  static int dimension(const Matrix &v) { check_matrix(v); return int(v.rows()); }
  static Matrix identity(int n) { return Matrix::Identity(n,n); }
  static MatrixSpectrum empty(int n) { return MatrixSpectrum::from_bands({},{},n); }
  static MatrixSpectrum make(std::vector<MatrixBand> b, std::vector<MatrixPole> p, int n) {
    return MatrixSpectrum::from_bands(std::move(b),std::move(p),n);
  }
  static void check(const Matrix &v, int n) {
    check_matrix(v);
    require(v.rows() == n,"Green function dimensions differ");
  }
  static Matrix invert(const Matrix &v) {
    check_matrix(v);
    const auto r = solve(v,identity(dimension(v)));
    if (r.reciprocal_condition < 1./cancellation_limit)
      warn("Green function inverse",1./r.reciprocal_condition,"reciprocal condition number ",
           r.reciprocal_condition,", relative residual ",r.relative_residual);
    return r.value;
  }
  static Matrix difference(const Matrix &a, const Matrix &b) { return matrix_self_energy(a,b).value; }
  static Matrix weighted(const MatrixSpectrum &s, Complex z, unsigned k) {
    Matrix v(s.dimension(),s.dimension());
    for (Eigen::Index j = 0; j < v.cols(); ++j)
      for (Eigen::Index i = 0; i < v.rows(); ++i) v(i,j) = s.element(i,j).weighted(z,k);
    return v;
  }
  static Matrix tail(const MatrixSpectrum &s, Complex z, const Matrix &a, const Matrix &) {
    const Matrix f = weighted(s,z,1), q = weighted(s,z,2);
    return -a*(q-f*solve(s(z),f).value)*a;
  }
  static std::vector<MatrixPole> poles(const MatrixSpectrum &s) {
    auto result = matrix_roots(s,{},0.,nullptr,false);
    for (auto &p : result) p.weight = -p.weight;
    return result;
  }
  static Matrix density(const Matrix &inv, const Matrix &a) {
    return hermitian_part(-inv*a*inv.adjoint());
  }
  static std::vector<MatrixPole> dyson_poles(const Matrix &c, const MatrixSpectrum &s) {
    const auto bath = s*(-1.);
    double radius = c.stableNorm();
    auto gaps = bath.continuum_support();
    for (auto [l,r] : bath.support()) radius = std::max({radius,std::abs(l),std::abs(r)});
    radius = 2*std::max(1.,radius+std::sqrt(bath.moment(0).stableNorm()));
    gaps.emplace_back(-radius,-radius);
    gaps.emplace_back(radius,radius);
    std::vector<MatrixPole> result;
    each_gap(gaps,[&](double l, double r) {
      for (auto &p : matrix_bound_states(-c,bath,l,r)) result.push_back(std::move(p));
    });
    return result;
  }
};
} // namespace detail

using MatrixGF = GreenFunction<MatrixSpectrum>;

} // namespace zeleno
