// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "interpolation.hpp"
#include <array>
#include <numeric>

namespace zeleno {

namespace detail {
inline double unresolved_gap(std::span<const double> x, std::span<const Complex> y, Complex z,
                             double distance = std::numeric_limits<double>::infinity()) {
  const double eta = std::abs(z.imag()), w = z.real();
  if (eta == 0) return 0.;
  if (std::isfinite(distance)) {
    if (eta >= resolution*distance) return 0.;
    if (x.empty()) return distance;
  } else if (x.empty() || eta >= resolution*std::max(std::abs(w-x.front()),std::abs(w-x.back()))) return 0.;
  // Only panels with at least one nonzero ordinate belong to the support.
  const size_t k = std::lower_bound(x.begin(),x.end(),w)-x.begin();
  for (size_t j = std::max<size_t>(1,k); j < x.size(); ++j)
    if (y[j-1] != 0. || y[j] != 0.) {
      distance = std::min(distance,std::max(0.,x[j-1]-w));
      break;
    }
  for (size_t j = std::min(k,x.size()-1); j > 0; --j)
    if (y[j-1] != 0. || y[j] != 0.) {
      distance = std::min(distance,std::max(0.,w-x[j]));
      break;
    }
  return std::isfinite(distance) && eta < resolution*distance ? distance : 0.;
}

inline void check_gap(std::span<const double> x, std::span<const Complex> y, Complex z,
                      double pole_distance = std::numeric_limits<double>::infinity()) {
  if (const double distance = unresolved_gap(x,y,z,pole_distance))
    warn("Hilbert transform",distance/std::abs(z.imag()),"at omega=",z.real(),", |eta|=",std::abs(z.imag()),
         " is tiny compared with the distance ",distance," to spectral support. Check the offset and inverse propagators.");
}

// Near a panel both arguments may have phase almost pi. Take the
// argument of u*conj(v) directly, scaling lengths by the panel width.
inline Complex panel_log(Complex u, Complex v, double h) {
  if (u == 0.) return -std::log(v);
  if (v == 0.) return std::log(u);
  const double a = u.real()/h, b = v.real()/h, y = u.imag()/h;
  const double norm = b*b+y*y;
  const double re = std::abs(a+b) < .5*norm ? .5*std::log1p((a+b)/norm)
                                             : std::log(u).real()-std::log(v).real();
  return {re,std::atan2(-y,std::fma(a,b,y*y))};
}

// Integrate a power of energy times the interpolant in the Bernstein basis.
// The binomial coefficients cancel against the beta integrals of the basis.
inline Complex continuum_moment(std::span<const double> x, std::span<const Complex> y,
                                std::span<const Complex> d, unsigned n, double unit = 1, double origin = 0) {
  Sum result;
  for (size_t j = 1; j < x.size(); ++j) {
    const double h = x[j]-x[j-1], a = (x[j-1]-origin)/unit, b = (x[j]-origin)/unit;
    const Shape s = shape(d,j,h,y[j]-y[j-1]);
    const double scale = h/double((n+1)*(n+2));
    for (unsigned k = 0; k <= n; ++k) {
      const double l = n+1-k, r = k+1;
      Complex term = l*y[j-1]+r*y[j];
      if (!d.empty()) term += (l*r/((n+3)*(n+4)))*((l+1)*s.l+(r+1)*s.r);
      result += scale*(std::pow(a,int(n-k))*std::pow(b,int(k)))*term;
    }
  }
  return result.value();
}

// Coefficients in q=(E-midpoint)/(h/2). Multiply the polynomial by E-origin
// before integration, rather than forming z*G(z)-M0 at large |z|.
inline Complex panel(double a, double b, Complex left, Complex right, Shape s, Complex z, unsigned order, double origin) {
  const double h = b-a;
  const Complex u = z-a, v = z-b;
  const Complex center = u - h/2;
  const Complex slope = right-left;
  const Complex even = (s.l+s.r)/8., odd = (s.r-s.l)/8.;
  std::array<Complex,6> c{left/2.+right/2.+even, slope/2.+odd, -even, -odd};
  unsigned degree = (s.l == 0. && s.r == 0.) ? 1 : 3;
  const double mid = std::midpoint(a-origin,b-origin);
  for (unsigned n = 0; n < order; ++n) {
    for (unsigned j = ++degree; j > 0; --j) c[j] = mid*c[j]+(h/2)*c[j-1];
    c[0] *= mid;
  }
  if (std::abs(center) > h) {
    // Expand about the midpoint instead of subtracting nearly equal logs.
    // Integrate the even and odd terms together, including for signed data.
    const Complex r = (h/center)*0.5;
    Complex result = 0, power = r;
    for (int k = 1; k < 65; k += 2) {
      Complex even_sum = 0, odd_sum = 0;
      for (unsigned j = 0; j <= degree; j += 2) {
        even_sum += c[j]/double(k+j);
        if (j < degree) odd_sum += c[j+1]/double(k+j+2);
      }
      result += (2.*power)*(even_sum+r*odd_sum);
      power *= r*r;
      if (std::abs(power) < std::abs(r)*1e-18) break;
    }
    return result;
  }
  // Use the nearest endpoint to preserve the exact log coefficient at
  // shared knots. Omit the two cancelling logs there, including at z=0.
  Complex fz = std::abs(u) < std::abs(v) ? left + slope*(u/h) : right + slope*(v/h);
  fz += (u/h)*(-v/h)*((-v/h)*s.l+(u/h)*s.r);
  if (z.imag() == 0 && z.real() > a && z.real() < b)
    fz = interpolate(left,right,s,u.real()/h,-v.real()/h);
  for (unsigned n = 0; n < order; ++n) fz *= z-origin;
  const Complex w = 2.*(center/h);
  Complex integral = fz*panel_log(u,v,h), quotient = 0;
  for (unsigned j = 1; j <= degree; ++j) {
    quotient = w*quotient + (j%2 ? 2./j : 0.);
    integral -= c[j]*quotient;
  }
  return integral;
}

inline Complex transform(std::span<const double> x, std::span<const Complex> y,
                         std::span<const Complex> d, Complex z, unsigned order = 0, double origin = 0) {
  require(finite(z), "Nonfinite frequency");
  require(order <= 2, "Energy weighting supports powers 0, 1 and 2");
  if (z.imag() == 0) z.imag(0.0); // upper rim, including negative zero
  if ((order == 0 || z != origin) && ((z == x.front() && y.front() != 0.0) || (z == x.back() && y.back() != 0.0)))
    throw std::domain_error("Logarithmic divergence at a nonzero band edge");
  // When the band is centered, opposite panels of H1 also cancel.
  // Extract M1 analytically and evaluate the even-weighted remainder.
  if (order == 1 && std::abs(z-origin)/2 > std::max(std::abs(x.front()-origin),std::abs(x.back()-origin)))
    return checked((continuum_moment(x,y,d,1,1.,origin)+transform(x,y,d,z,2,origin))/(z-origin));
  Sum result;
  for (size_t j = 1; j < x.size(); ++j) {
    const Shape s = shape(d,j,x[j]-x[j-1],y[j]-y[j-1]);
    result += panel(x[j-1],x[j],y[j-1],y[j],s,z,order,origin);
  }
  return result.value();
}
} // namespace detail

inline Complex hilbert(std::span<const double> x, std::span<const Complex> density, Complex z,
                       Interpolation interpolation = Interpolation::linear, unsigned order = 0) {
  detail::check_table(x, density);
  detail::check_gap(x,density,z);
  return detail::transform(x,density,detail::slopes(x,density,interpolation),z,order);
}

inline Complex hilbert(std::span<const double> x, std::span<const double> density, Complex z,
                       Interpolation interpolation = Interpolation::linear, unsigned order = 0) {
  return hilbert(x,std::vector<Complex>(density.begin(),density.end()),z,interpolation,order);
}

enum class KKEndpoint { physical, subtracted };

// Input: signed imaginary part, not -Im G/pi. Output: Re G on a separate mesh.
inline std::vector<double> kramers_kronig(std::span<const double> x, std::span<const double> imaginary,
                                        std::span<const double> omega, double constant = 0,
                                        Interpolation interpolation = Interpolation::linear,
                                        KKEndpoint endpoint = KKEndpoint::physical) {
  std::vector<Complex> y(imaginary.begin(), imaginary.end());
  detail::check_table(x, y);
  detail::require(std::isfinite(constant), "Nonfinite static term");
  const auto d = detail::slopes(x,y,interpolation);
  std::vector<double> out;
  out.reserve(omega.size());
  for (double w : omega) {
    if (endpoint == KKEndpoint::subtracted && (w == x.front() || w == x.back())) {
      // The NRG endpoint diagnostic drops the entire constant part.
      // Translation leaves all Steffen slopes unchanged.
      const auto edge = w == x.front() ? y.front() : y.back();
      auto shifted = y;
      for (auto &v : shifted) v -= edge;
      out.push_back(detail::checked(constant-detail::transform(x,shifted,d,w).real()/pi).real());
    } else out.push_back(detail::checked(constant-detail::transform(x,y,d,w).real()/pi).real());
  }
  return out;
}

// The product of principal roots has the branch asymptotic to z at infinity.
inline Complex band_root(Complex z, double D) {
  detail::require(D > 0 && std::isfinite(D) && detail::finite(z), "Invalid half-bandwidth or frequency");
  if (z.imag() == 0) z.imag(0.0);
  return detail::checked(std::sqrt(z-D)*std::sqrt(z+D));
}

inline Complex semicircle(Complex z, double D = 1) {
  return detail::checked(2.0/(z+band_root(z, D)));
}

inline Complex chain(Complex z, double D = 1) {
  auto root = band_root(z, D);
  if (root == 0.0) throw std::domain_error("Inverse square-root singularity at the band edge");
  return detail::checked(1.0/root);
}

} // namespace zeleno
