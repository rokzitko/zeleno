// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "spectrum.hpp"

namespace zeleno {

struct DysonResult {
  Complex value;
  double cancellation;
};

struct DysonSeries {
  std::vector<Complex> value;
  std::vector<double> cancellation;
};

namespace detail {
template<class Solve>
DysonSeries dyson_series(std::span<const Complex> g0, std::span<const Complex> other, Solve solve) {
  require(!g0.empty() && g0.size() == other.size(), "Expected matching nonempty Dyson inputs");
  DysonSeries result;
  WarningBatch warnings;
  result.value.reserve(g0.size());
  result.cancellation.reserve(g0.size());
  for (size_t j = 0; j < g0.size(); ++j) {
    warnings.index = j;
    const auto r = solve(g0[j],other[j]);
    result.value.push_back(r.value);
    result.cancellation.push_back(r.cancellation);
  }
  warnings.flush();
  return result;
}

inline Complex inverse(Complex v) {
  require(finite(v), "Nonfinite Dyson input");
  if (v == 0.0) throw std::domain_error("Singular Dyson equation");
  return checked(1.0/v);
}
inline double cancellation(Complex a, Complex b, Complex difference) {
  if (difference == 0.0) return std::numeric_limits<double>::infinity();
  return std::abs(a/difference)+std::abs(b/difference);
}

inline double max_component(Complex z) {
  return std::max(std::abs(z.real()),std::abs(z.imag()));
}

// Split zeta componentwise. Add the excluded terms directly to Delta:
// their products with G would be too small to retain the low bits, or
// so large that even the unit term would be below one ulp.
inline Complex bath_product_term(Complex zeta, int g_exponent) {
  const auto keep = [g_exponent](double x) {
    if (x == 0.) return 0.;
    using Limits = std::numeric_limits<double>;
    const int e = g_exponent+std::ilogb(std::abs(x));
    return e < Limits::min_exponent+Limits::digits || e >= Limits::digits ? 0. : x;
  };
  return {keep(zeta.real()),keep(zeta.imag())};
}

// Each FMA recovers the rounding error of one real product, including
// products near unity in the Dyson and hybridization residuals.
inline void subtract_product(Sum &sum, Complex a, Complex b) {
  const auto add = [&](double x, double y, double u, double v) {
    const double re = x*y, im = u*v;
    sum += Complex(re,im);
    sum += Complex(std::fma(x,y,-re),std::fma(u,v,-im));
  };
  add(-a.real(),b.real(),-a.real(),b.imag());
  add(a.imag(),b.imag(),-a.imag(),b.real());
}

inline constexpr double cancellation_limit = 0x1p26; // 1/sqrt(binary64 epsilon)

inline void check_formation(double factor) {
  if (factor > cancellation_limit)
    warn("Dyson inversion",factor,"cancellation factor ",factor,
         " in I - G0 Sigma. Check input precision near the pole.");
}

inline void positive_measure(const Spectrum &dos) {
  const auto positive = [](Complex w) { return w.imag() == 0 && w.real() >= 0; };
  for (const auto &b : dos.bands())
    for (const auto &w : b.density) require(positive(w), "Expected a nonnegative real DOS");
  for (const auto &p : dos.poles()) require(positive(p.weight), "Expected nonnegative real DOS weights");
}

inline double dos_mass(const Spectrum &dos, double tolerance) {
  require(tolerance >= 0 && std::isfinite(tolerance), "Invalid DOS normalization tolerance");
  positive_measure(dos);
  const double mass = dos.moment(0).real();
  require(mass > 0 && std::abs(mass-1) <= tolerance, "DOS must have unit weight");
  return mass;
}
} // namespace detail

inline DysonResult dyson(Complex g0, Complex sigma) {
  detail::require(detail::finite(g0) && detail::finite(sigma), "Nonfinite Dyson input");
  if (g0 == 0.) throw std::domain_error("Singular Dyson equation");
  // When the product is large it cannot cancel unity. Divide first
  // there so even very large finite inputs need no overflowing product.
  if (detail::max_component(sigma) > 4/detail::max_component(g0)) {
    const Complex a = detail::inverse(g0);
    const Complex delta = a-sigma;
    // For a real denominator divide directly, avoiding the extra scaling
    // and rounding of a general complex reciprocal.
    const Complex value = delta.imag() == 0 ? detail::checked(1./delta.real()) : detail::inverse(delta);
    return {value,detail::cancellation(a,sigma,delta)};
  }
  detail::Sum sum;
  sum += 1.;
  detail::subtract_product(sum,g0,sigma);
  const Complex denominator = sum.value();
  if (denominator == 0.) throw std::domain_error("Singular Dyson equation");
  const double factor = (1+std::abs(1.-denominator))/std::abs(denominator);
  detail::check_formation(factor);
  return {detail::checked(g0/denominator),factor};
}

inline DysonResult self_energy(Complex g0, Complex g) {
  const Complex a = detail::inverse(g0), b = detail::inverse(g);
  // Nearby inputs can have identical rounded inverses. Subtract first,
  // then divide twice to avoid overflow or underflow of the product.
  const Complex delta = g-g0;
  const auto value = detail::finite(delta) && std::abs(delta) <= .5*std::abs(g0)
                   ? (delta/g0)/g : a-b;
  return {detail::checked(value),detail::cancellation(a,b,value)};
}

inline DysonSeries dyson(std::span<const Complex> g0, std::span<const Complex> sigma) {
  return detail::dyson_series(g0,sigma,[](Complex a, Complex b) { return dyson(a,b); });
}

inline DysonSeries self_energy(std::span<const Complex> g0, std::span<const Complex> g) {
  return detail::dyson_series(g0,g,[](Complex a, Complex b) { return self_energy(a,b); });
}

inline Complex improved_self_energy(Complex hartree, Complex g, Complex left, Complex right, Complex composite) {
  detail::Sum sum;
  sum += hartree;
  sum += composite;
  sum += -left*detail::inverse(g)*right;
  return sum.value();
}

// zeta already excludes the local level and the self-energy.
inline DysonResult hybridization(Complex zeta, Complex g) {
  detail::require(detail::finite(zeta), "Nonfinite inverse local propagator");
  detail::require(detail::finite(g), "Nonfinite Dyson input");
  if (g == 0.) throw std::domain_error("Singular Dyson equation");
  // A large product cannot cancel unity and may overflow.
  Complex value;
  if (detail::max_component(zeta) > 4/detail::max_component(g))
    value = detail::checked(zeta-1./g);
  else {
    const auto near = detail::bath_product_term(zeta,std::ilogb(detail::max_component(g)));
    detail::Sum sum;
    sum += -1.;
    detail::subtract_product(sum,-near,g);
    value = detail::checked(sum.value()/g+(zeta-near));
  }
  // Recover the reciprocal only in scaled units: it need not fit in
  // binary64 even when Delta and the cancellation factor both do.
  const double scale = std::max({1.,detail::max_component(zeta),detail::max_component(value)});
  const auto a = zeta/scale, d = value/scale;
  return {value,detail::cancellation(a,a-d,d)};
}

// z is the argument of the DOS Hilbert transform. Subtract the mean
// dispersion only once. The two forms are identical for the represented
// measure, including when its weight differs from one by quadrature error.
inline DysonResult lattice_hybridization(const Spectrum &dos, Complex z, double normalization_tolerance = 1e-10) {
  const double mass = detail::dos_mass(dos,normalization_tolerance);
  detail::WarningBatch warnings;
  const auto g = dos(z);
  if (g == 0.) throw std::domain_error("Hybridization undefined at a zero of the local Green function");
  // Center the weights *before* integration. Retain the residual first
  // moment because even the best representable origin may not equal M1/M0.
  const double origin = dos.moment(1).real()/mass;
  const auto f = dos.weighted_about(z,1,origin), q = dos.weighted_about(z,2,origin);
  warnings.flush();
  const auto ratio = detail::checked(f/g), mean = detail::checked(dos.moment_about(1,origin)/mass);
  const auto product = detail::checked(f*ratio);
  // Near a sharp line the Schur complement may lose digits. Conversely
  // at high frequency a nonzero band center can swamp the ratio's tail.
  const double c1 = detail::cancellation(ratio,mean,ratio-mean);
  const double c2 = detail::cancellation(q,product,q-product);
  if (c1 < c2) return {detail::checked(ratio-mean),c1};
  return {detail::checked((q-product)/mass),c2};
}

} // namespace zeleno
