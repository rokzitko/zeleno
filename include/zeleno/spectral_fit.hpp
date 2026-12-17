// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "common.hpp"

namespace zeleno {

struct SpectralFit {
  std::vector<double> weights;
  size_t iterations;
  double chi_square, max_pull, gap;
};

namespace detail {
using FitColumn = std::vector<double>;

inline double fit_dot(const FitColumn &x, const FitColumn &y, size_t first = 0) {
  double s = 0.;
  for (size_t i = first; i < x.size(); ++i) s += x[i]*y[i];
  return checked(s).real();
}

inline void fit_reflect(FitColumn &b, const FitColumn &v, size_t k, double t) {
  double s = b[k];
  for (size_t i = k+1; i < b.size(); ++i) s += v[i]*b[i];
  s *= t;
  b[k] -= s;
  for (size_t i = k+1; i < b.size(); ++i) b[i] -= s*v[i];
}

// Closest point to zero in the affine hull of the selected columns.
// Eliminate the largest weight and solve for the rest by Householder QR.
// The normal equations can be singular even for well-resolved samples.
inline FitColumn affine_weights(const std::vector<FitColumn> &columns, const std::vector<size_t> &face,
                                std::vector<FitColumn> &a, FitColumn &tau) {
  const auto &origin = columns[face[0]];
  const size_t n = face.size()-1, m = origin.size();
  a.resize(n+1,FitColumn(m));
  tau.resize(n);
  for (size_t k = 0; k < n; ++k)
    for (size_t i = 0; i < m; ++i) a[k][i] = columns[face[k+1]][i]-origin[i];
  for (size_t i = 0; i < m; ++i) a[n][i] = -origin[i];
  for (size_t k = 0; k < n; ++k) {
    auto &v = a[k];
    double r = 0.;
    for (size_t i = k; i < m; ++i) r += v[i]*v[i];
    if (!(r > 0. && std::isfinite(r)))
      throw std::runtime_error("Unresolved spectral basis; check scales or use a positive ridge");
    const double d = -std::copysign(std::sqrt(r),v[k]);
    tau[k] = 1.-v[k]/d;
    for (size_t i = k+1; i < m; ++i) v[i] /= v[k]-d;
    v[k] = d;
    for (size_t j = k+1; j <= n; ++j) fit_reflect(a[j],v,k,tau[k]);
  }
  FitColumn w(n+1);
  Sum total;
  for (size_t j = n; j > 0; --j) {
    const size_t k = j-1;
    double x = a[n][k];
    for (size_t l = j; l < n; ++l) x -= a[l][k]*w[l+1];
    w[j] = checked(x/a[k][k]).real();
    total += w[j];
  }
  w[0] = 1.-total.value().real();
  return w;
}
} // namespace detail

// basis[j][i] is observation i of a component of unit spectral mass.
// Minimize sum_i |(K w - values)_i/errors_i|^2 + ridge^2 ||w||^2
// over nonnegative real weights summing to mass.
inline SpectralFit fit_spectral_weights(std::span<const std::vector<Complex>> basis,
    std::span<const Complex> values, double mass = 1., std::span<const double> errors = {},
    double ridge = 0., double atol = 1e-10, size_t limit = 1000) {
  using detail::FitColumn;
  using detail::require;
  const size_t n = basis.size(), m = values.size();
  require(n && m && (errors.empty() || errors.size() == m), "Expected components and matching nonempty data");
  require(mass >= 0. && std::isfinite(mass) && ridge >= 0. && std::isfinite(ridge) &&
          atol > 0. && std::isfinite(atol) && limit, "Invalid spectral fit controls");
  for (double s : errors) require(s > 0. && std::isfinite(s), "Expected finite positive uncertainties");
  // With unit-sum fractions the residual is a convex combination of
  // these columns, including the optional penalty as extra observations.
  const size_t rows = 2*m+(ridge ? n : 0);
  std::vector<FitColumn> columns(n,FitColumn(rows));
  FitColumn norm(n);
  for (size_t j = 0; j < n; ++j) {
    require(basis[j].size() == m, "Expected one response per observation");
    auto &c = columns[j];
    for (size_t i = 0; i < m; ++i) {
      require(detail::finite(basis[j][i]) && detail::finite(values[i]), "Nonfinite spectral fit input");
      const auto v = detail::checked((mass*basis[j][i]-values[i])/(errors.empty() ? 1. : errors[i]));
      c[2*i] = v.real();
      c[2*i+1] = v.imag();
    }
    if (ridge) c[2*m+j] = mass*ridge;
    norm[j] = std::sqrt(detail::fit_dot(c,c));
  }
  const size_t start = std::min_element(norm.begin(),norm.end())-norm.begin();
  std::vector<size_t> face{start};
  std::vector<FitColumn> qr;
  FitColumn w(n), tau, d(rows);
  w[start] = 1.;
  for (size_t step = 0; step < limit; ++step) {
    for (;;) {
      auto anchor = std::max_element(face.begin(),face.end(),[&](size_t a, size_t b) { return w[a] < w[b]; });
      std::iter_swap(face.begin(),anchor);
      const auto target = detail::affine_weights(columns,face,qr,tau);
      // Move only to the first boundary, then refit the smaller face.
      size_t drop = face.size();
      double fraction = 1.;
      for (size_t k = 0; k < face.size(); ++k) {
        if (target[k] > 0.) continue;
        const double x = w[face[k]];
        const double t = x ? x/(x-target[k]) : 0.;
        if (t <= fraction) { fraction = t; drop = k; }
      }
      if (drop == face.size()) {
        for (size_t k = 0; k < face.size(); ++k) w[face[k]] = target[k];
        break;
      }
      for (size_t k = 0; k < face.size(); ++k) {
        double &x = w[face[k]];
        x = std::max(0.,std::lerp(x,target[k],fraction));
      }
      w[face[drop]] = 0.;
      face.erase(face.begin()+drop);
    }
    // Project out directions along the face: the active weights can
    // readjust. Otherwise a nearly parallel edge can hide a large gain.
    // In the trailing QR rows the transformed RHS is minus the residual.
    const size_t rank = tau.size(), anchor = face[0];
    const auto &rhs = qr.back();
    const double residual = std::sqrt(detail::fit_dot(rhs,rhs,rank));
    constexpr double eps = 64*std::numeric_limits<double>::epsilon();
    double best = atol+eps*norm[anchor], gap = 0.;
    size_t add = n;
    for (size_t j = 0; j < n; ++j) {
      if (w[j] > 0.) continue;
      for (size_t i = 0; i < rows; ++i) d[i] = columns[j][i]-columns[anchor][i];
      for (size_t k = 0; k < rank; ++k) detail::fit_reflect(d,qr[k],k,tau[k]);
      const double gain = detail::fit_dot(rhs,d,rank);
      gap = std::max(gap,gain);
      if (gain <= eps*(norm[j]+norm[anchor])*residual) continue;
      const double length = std::sqrt(detail::fit_dot(d,d,rank));
      if (length > 0. && gain > best*length) {
        add = j;
        best = gain/length;
      }
    }
    if (add == n) {
      double chi = 0., worst = 0.;
      for (size_t i = 0; i < 2*m; i += 2) {
        detail::Sum sum;
        for (size_t j : face) sum += w[j]*Complex(columns[j][i],columns[j][i+1]);
        const double pull = std::abs(sum.value());
        chi += pull*pull;
        worst = std::max(worst,pull);
      }
      for (double &x : w) x *= mass;
      return {std::move(w),step+1,detail::checked(chi).real(),worst,gap};
    }
    face.push_back(add);
  }
  throw std::runtime_error("Spectral fit did not converge; check the basis, uncertainties and iteration limit");
}

} // namespace zeleno
