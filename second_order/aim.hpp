// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <zeleno/batch.hpp>
#include <zeleno/samples.hpp>
#include <numeric>
#include <tuple>

namespace aim {

using zeleno::Complex;
using zeleno::MatsubaraGF;
using zeleno::RealFrequencyGF;
using Values = std::vector<Complex>;
using Grid = std::vector<double>;

template<class GF> struct Solution {
  GF g, sigma;
  double n, n_ref, level; // per spin; Sigma(infinity) = U*n_ref
  Grid residuals;
};

class Matsubara {
  double beta;
  Grid omega, tau;
  Values inverse;

public:
  using Sample = MatsubaraGF;

  Matsubara(const Sample &delta, int panels) : beta(delta.beta()), omega(delta.omega()) {
    if (delta.statistics() != zeleno::Statistics::fermion || panels < 2 || panels%2)
      throw std::invalid_argument("Expected fermions and a positive even number of time panels");
    const auto &d = delta.values();
    for (size_t j = 0; j < d.size(); ++j) {
      if (std::abs(d[j]-std::conj(d[d.size()-1-j])) > 1e-13+1e-12*std::abs(d[j]) ||
          d[j].imag()*omega[j] > 0)
        throw std::invalid_argument("Expected a causal, conjugate-symmetric hybridization");
      inverse.push_back(Complex(0,omega[j])-d[j]);
    }
    for (int j = 0; j < panels; ++j) tau.push_back(j*(beta/panels));
    tau.push_back(beta);
  }

  Sample sample(const Values &v) const { return Sample(omega,v,beta); }
  Sample bare(double level) const {
    Values v;
    for (auto q : inverse) v.push_back(1./(q-level));
    return sample(v);
  }
  double occupation(const Sample &g, double level) const {
    const double n = -zeleno::iw_to_tau(g.values(),beta,beta,1.,level).real();
    if (!(n >= 0 && n <= 1))
      throw std::domain_error("Unphysical occupation; check the Matsubara cutoff and moments");
    return n;
  }
  Values diagram(const Sample &g, double level) const {
    const auto gt = g.to_tau(tau,Values{1.,level});
    const auto &t = gt.values();
    Values p;
    // -g(-tau) = g(beta-tau), including the one-sided limits.
    for (size_t j = 0; j < t.size(); ++j) p.push_back(t[j]*t[j]*t[t.size()-1-j]);
    return zeleno::ImaginaryTimeGF(tau,std::move(p),beta).to_iw(int(omega.size()/2)).values();
  }
};

class RealAxis {
  double h;
  Grid omega, f, support;
  Values inverse, points;

  Grid density(const RealFrequencyGF &g) const {
    if (g.eta() != 0 || g.statistics() != zeleno::Statistics::fermion || g.omega() != omega)
      throw std::invalid_argument("Expected fermionic boundary values on the hybridization mesh");
    Grid a;
    for (auto v : g.values()) a.push_back(-v.imag()/zeleno::pi);
    a.front() *= .5;
    a.back() *= .5;
    if (*std::min_element(a.begin(),a.end()) < -1e-13 ||
        std::abs(h*std::accumulate(a.begin(),a.end(),0.)-1) > 1e-3)
      throw std::domain_error("Check causality, mesh, cutoff and missing discrete spectral weight");
    return a;
  }
  static Grid convolve(const Grid &a, const Grid &b) {
    Grid c(a.size()+b.size()-1);
    for (size_t i = 0; i < a.size(); ++i)
      if (a[i] != 0.)
        for (size_t j = 0; j < b.size(); ++j) c[i+j] += a[i]*b[j];
    return c;
  }

public:
  using Sample = RealFrequencyGF;

  RealAxis(const Sample &delta, double beta) : omega(delta.omega()) {
    if (delta.statistics() != zeleno::Statistics::fermion || delta.eta() != 0 ||
        !(beta > 0 && std::isfinite(beta)))
      throw std::invalid_argument("Expected fermionic boundary values (eta=0) and finite beta > 0");
    const auto m = omega.size()/2;
    h = omega.back()/m;
    for (size_t j = 0; j < omega.size(); ++j) {
      if (omega.size()%2 != 1 || h <= 0 ||
          std::abs(omega[j]-h*(double(j)-m)) > 1e-14*omega.back())
        throw std::invalid_argument("Expected a uniform grid from -W to W including zero");
      if (delta.values()[j].imag() > 0)
        throw std::invalid_argument("Expected a causal hybridization");
      points.emplace_back(omega[j],0.);
      inverse.push_back(omega[j]-delta.values()[j]);
      f.push_back(zeleno::fermi(omega[j],1/beta));
    }
    for (size_t j = 0; j <= 6*m; ++j) support.push_back(h*(double(j)-3*m));
  }

  Sample sample(const Values &v) const { return Sample(omega,v); }
  Sample bare(double level) const {
    Values v;
    for (auto q : inverse) {
      if (q == level) throw std::domain_error("Pole on the mesh; expected a resolved continuum");
      v.push_back(1./(q-level));
    }
    return sample(v);
  }
  double occupation(const Sample &g, double) const {
    const auto a = density(g);
    // Use the canonical sum rule for the constant part of f.
    double sum = 0;
    for (size_t j = 0; j < a.size(); ++j) sum += a[j]*(f[j]-.5);
    const double n = .5+h*sum;
    if (!(n >= 0 && n <= 1))
      throw std::domain_error("Unphysical occupation; refine the real-frequency mesh");
    return n;
  }
  Values diagram(const Sample &g, double) const {
    const auto a = density(g);
    Grid occupied, empty;
    for (size_t j = 0; j < a.size(); ++j) {
      occupied.push_back(a[j]*f[j]);
      empty.push_back(a[j]*f[a.size()-1-j]);
    }
    const auto channel = [](const Grid &x, const Grid &y) {
      return convolve(convolve(x,x),Grid(y.rbegin(),y.rend()));
    };
    auto rho = channel(occupied,empty);
    const auto other = channel(empty,occupied);
    for (size_t j = 0; j < rho.size(); ++j) rho[j] = h*h*(rho[j]+other[j]);
    return zeleno::TransformPlan(zeleno::Spectrum(support,rho)).evaluate(points);
  }
};

namespace detail {

inline void check(double ed, double U) {
  if (!std::isfinite(ed) || !std::isfinite(U) || U < 0)
    throw std::invalid_argument("Expected finite ed and repulsive U >= 0");
}

template<class Axis>
auto noninteracting(const Axis &axis, double ed) {
  auto g = axis.bare(ed);
  const double n = axis.occupation(g,ed);
  auto zero = axis.sample(Values(g.values().size()));
  return Solution{std::move(g),std::move(zero),n,n,ed,Grid{0.}};
}

// x parametrizes the auxiliary level ed + U*x on the physical branch.
template<class Trial>
auto match(Trial trial) {
  double lo = 0, hi = 1;
  Grid residuals;
  for (int k = 0; k < 60; ++k) {
    const double x = (lo+hi)/2;
    auto [mismatch,value] = trial(x);
    residuals.push_back(std::abs(mismatch));
    if (std::abs(mismatch) <= 1e-11) return std::pair{std::move(value),std::move(residuals)};
    if (mismatch > 0) lo = x;
    else hi = x;
  }
  throw std::runtime_error("Occupation matching failed on [ed, ed+U]");
}

template<class Axis>
auto hartree(const Axis &axis, double ed, double U) {
  return match([&](double x) {
    const double level = ed+U*x;
    auto g = axis.bare(level);
    const double n = axis.occupation(g,level);
    return std::pair{n-x,std::tuple{std::move(g),n,level}};
  });
}

} // namespace detail

template<class Axis>
auto sopt(const Axis &axis, double ed, double U) {
  detail::check(ed,U);
  if (U == 0) return detail::noninteracting(axis,ed);
  auto [ref,residuals] = detail::hartree(axis,ed,U);
  const auto &[g0,n0,level] = ref;
  auto p = axis.diagram(g0,level);
  for (auto &v : p) v = U*n0+U*U*v;
  auto sigma = axis.sample(p);
  auto g = axis.bare(ed).dyson(sigma);
  const double n = axis.occupation(g,ed+U*n0);
  return Solution{std::move(g),std::move(sigma),n,n0,level,std::move(residuals)};
}

template<class Axis>
auto ipt(const Axis &axis, double ed, double U) {
  detail::check(ed,U);
  if (U == 0) return detail::noninteracting(axis,ed);
  const auto bare = axis.bare(ed);
  auto [result,residuals] = detail::match([&](double x) {
    const double level = ed+U*x;
    const auto ref = axis.bare(level);
    const double n0 = axis.occupation(ref,level);
    if (!(n0 > 0 && n0 < 1))
      throw std::domain_error("IPT needs a resolved, partially occupied auxiliary level");
    auto p = axis.diagram(ref,level);
    // At n=n0 the moment prefactor is one. Match the atomic pole at ed+U*(1-n).
    const double b = U*(1-n0-x)/(n0*(1-n0));
    for (auto &v : p) v = U*n0+U*U*v/(1.-b*v);
    auto sigma = axis.sample(p);
    auto g = bare.dyson(sigma);
    const double n = axis.occupation(g,ed+U*n0);
    return std::pair{n0-n,Solution{std::move(g),std::move(sigma),n,n0,level,Grid{}}};
  });
  result.residuals = std::move(residuals);
  return result;
}

template<class Axis>
auto born(const Axis &axis, double ed, double U, double mixing = .4, double tol = 1e-9,
          int max_iter = 150) {
  detail::check(ed,U);
  if (!(mixing > 0 && mixing <= 1 && tol > 0 && std::isfinite(tol)) || max_iter < 1)
    throw std::invalid_argument("Invalid mixing, tolerance or iteration limit");
  if (U == 0) return detail::noninteracting(axis,ed);
  const auto bare = axis.bare(ed);
  double n_ref = std::get<1>(detail::hartree(axis,ed,U).first);
  Values values(bare.values().size(),U*n_ref);
  Grid residuals;
  for (int k = 0; k < max_iter; ++k) {
    auto sigma = axis.sample(values);
    auto g = bare.dyson(sigma);
    const double level = ed+U*n_ref;
    const double n = axis.occupation(g,level);
    const auto p = axis.diagram(g,level);
    double error = U*std::abs(n-n_ref);
    for (size_t j = 0; j < p.size(); ++j) {
      const auto step = U*n+U*U*p[j]-values[j];
      error = std::max(error,std::abs(step));
      values[j] += mixing*step;
    }
    residuals.push_back(error);
    if (error <= tol)
      return Solution{std::move(g),std::move(sigma),n,n_ref,level,std::move(residuals)};
    n_ref += mixing*(n-n_ref);
  }
  throw std::runtime_error("Second Born did not converge");
}

} // namespace aim
