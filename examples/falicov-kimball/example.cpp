#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const double c = 2/zeleno::pi;
  const zeleno::GF h(zeleno::Spectrum::from_bands({
    zeleno::Band({-1.,1.},{c,c},.5,.5)}));
  for (auto [u,eta] : zeleno::read_table<double,double>("input.dat")) {
    const zeleno::Complex w(0,eta);
    zeleno::Complex g, sigma;
    double lo = 0., hi = 2., y = 0.;
    for (int j = 0; j < 60; ++j) {
      y = (lo+hi)/2;
      sigma = (u*u/4)/zeleno::Complex(0,eta+y/4);
      g = h(w-sigma);
      if (-g.imag() > y) lo = y;
      else hi = y;
    }
    const auto bath = zeleno::hybridization(w-sigma,g);
    if (std::abs(bath.value-g/4.) > 1e-12) return 1;
    std::cout << std::setprecision(16) << u << ' ' << eta << ' ' << y << ' '
              << -eta*sigma.imag() << ' ' << -bath.value.imag() << '\n';
  }
}
