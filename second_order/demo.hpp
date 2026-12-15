// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "aim.hpp"
#include <iomanip>
#include <iostream>

namespace demo {

inline aim::Matsubara matsubara(double D, double V, double beta, int count, int panels) {
  const auto iw = zeleno::matsubara_grid(count,beta,zeleno::Statistics::fermion,true);
  aim::Grid omega;
  aim::Values delta;
  for (auto z : iw) {
    omega.push_back(z.imag());
    delta.push_back(V*V*zeleno::semicircle(z,D));
  }
  return aim::Matsubara(zeleno::MatsubaraGF(omega,delta,beta),panels);
}

inline aim::RealAxis real_axis(double D, double V, double beta, double W, int m) {
  if (m < 1) throw std::invalid_argument("Expected a positive mesh size");
  aim::Grid omega;
  aim::Values delta;
  for (int j = -m; j <= m; ++j) {
    const double w = (W/m)*j;
    omega.push_back(w);
    delta.push_back(V*V*zeleno::semicircle(w,D));
  }
  return aim::RealAxis(zeleno::RealFrequencyGF(omega,delta),beta);
}

template<class GF>
void write(double ed, const aim::Solution<GF> &r) {
  std::cout << std::setprecision(16) << "# steps " << r.residuals.size()
            << " residual " << r.residuals.back() << '\n'
            << "# ed omega ReG ImG ReSigma ImSigma n n_ref level\n";
  for (size_t j = 0; j < r.g.values().size(); ++j) {
    const auto g = r.g.values()[j], s = r.sigma.values()[j];
    std::cout << ed << ' ' << r.g.omega()[j] << ' ' << g.real() << ' ' << g.imag() << ' '
              << s.real() << ' ' << s.imag() << ' ' << r.n << ' ' << r.n_ref << ' ' << r.level << '\n';
  }
}

} // namespace demo
