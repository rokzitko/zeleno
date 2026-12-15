// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "gf.hpp"

namespace zeleno {
namespace detail {

// Sum (beta/(2*pi*(a+j)))^p for j >= 0. Shift the lower limit well
// beyond p before using Euler-Maclaurin. Computing just the omitted pairs
// avoids subtracting a large asymptote at the first frequencies.
inline double omitted_power(double a, unsigned p, double beta) {
  const double scale = beta/(2*pi);
  Sum result;
  for (; a < 48; ++a) result += std::pow(scale/a,int(p));
  // B_(2k)/(2k)!
  constexpr double coeff[]{1./12,-1./720,1./30240,-1./1209600,1./47900160,
                           -691./1307674368000.,1./74724249600.,-3617./10670622842880000.};
  double tail = a/(p-1)+.5, factor = p/a;
  for (size_t j = 0; j < std::size(coeff); ++j) {
    tail += coeff[j]*factor;
    factor *= ((p+2*j+1)/a)*((p+2*j+2)/a);
  }
  result += std::pow(scale/a,int(p))*tail;
  return result.value().real();
}

inline std::vector<Complex> summable(std::vector<Complex> c) {
  require(c[0] == 0. && c[1] == 0.,"Subtract static and growing terms before summation");
  return {c.begin()+2,c.end()};
}
} // namespace detail

// Equal-time 0^- prescription, for either statistics. The symmetric sum
// alone would miss half the jump. The supplied Bose zero mode enters once.
inline Complex matsubara_sum(std::span<const Complex> values, double beta, std::span<const Complex> moments,
                             Statistics statistics = Statistics::fermion) {
  const size_t n = values.size()/2;
  detail::require(beta > 0 && std::isfinite(beta) && !values.empty() &&
                  values.size()%2 == size_t(statistics == Statistics::boson),"Invalid full Matsubara mesh");
  detail::require(moments.size() <= 17,"Expected at most 17 moments");
  for (auto v : moments) detail::require(detail::finite(v),"Nonfinite moment");
  for (auto v : values) detail::require(detail::finite(v),"Nonfinite Matsubara sample");
  detail::Sum result;
  for (size_t j = 0; j < n; ++j) {
    result += values[j]/beta;
    result += values[values.size()-1-j]/beta;
  }
  if (statistics == Statistics::boson) result += values[n]/beta;
  if (!moments.empty()) result += .5*moments.front();
  for (unsigned p = 2; p <= moments.size(); p += 2) {
    if (moments[p-1] == 0.) continue;
    const double a = n+(statistics == Statistics::fermion ? .5 : 1.);
    result += (p%4 ? -2. : 2.)*moments[p-1]*(detail::omitted_power(a,p,beta)/beta);
  }
  return result.value();
}

inline Complex matsubara_sum(const MatsubaraGF &g, std::span<const Complex> moments) {
  return matsubara_sum(g.values(),g.beta(),moments,g.statistics());
}

inline Complex matsubara_sum(const GF &g, double beta, int count = 128, unsigned moments = 8,
                             Statistics statistics = Statistics::fermion) {
  detail::require(moments >= 1 && moments <= 17,"Expected 1 to 17 moments");
  const auto tail = detail::summable(g.high_frequency(moments));
  return matsubara_sum(g(matsubara_grid(count,beta,statistics,true)),beta,tail,statistics);
}

inline Complex matsubara_sum_product(const GF &a, const GF &b, double beta, int count = 128,
                                     unsigned moments = 8, Statistics statistics = Statistics::fermion) {
  detail::require(moments >= 1 && moments <= 17,"Expected 1 to 17 moments");
  const auto x = a.high_frequency(moments+1), y = b.high_frequency(moments+1);
  std::vector<Complex> c;
  for (unsigned j = 0; j <= moments+2; ++j) {
    detail::Sum sum;
    for (unsigned k = 0; k <= j; ++k) sum += x[k]*y[j-k];
    if (j == 0) detail::require(sum.value() == 0.,"Quadratically growing product");
    else c.push_back(sum.value());
  }
  const auto tail = detail::summable(c);
  auto grid = matsubara_grid(count,beta,statistics,true);
  for (auto &z : grid) z = a(z)*b(z);
  return matsubara_sum(grid,beta,tail,statistics);
}

inline Complex bubble(const GF &a, const GF &b, double beta, int transfer = 0,
                      int count = 128, unsigned moments = 8) {
  detail::require(count > 0 && -count < transfer && transfer < count,"Transfer outside fermion cutoff");
  const Complex shift(0,matsubara(transfer,beta,Statistics::boson));
  return -matsubara_sum_product(a,b(GF::frequency()+shift),beta,count,moments);
}

} // namespace zeleno
