#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const zeleno::Spectrum s({-1.,1.},{.5,.5});
  const std::vector<zeleno::Complex> mesh{{0.,1.}};
  for (auto [tol] : zeleno::read_table<double>("input.dat")) {
    const auto c = zeleno::compress(s,mesh,tol,.5);
    const double err = std::abs(c.spectrum(mesh[0])+mesh[0]*zeleno::pi/4.);
    if (err > c.bounds[0] || c.bounds[0] > tol || c.occupation_bound > tol ||
        std::abs(c.spectrum.occupation(.5)-.5) > c.occupation_bound) return 1;
    std::cout << std::setprecision(16) << tol << ' ' << c.spectrum.poles().size()
              << ' ' << c.bounds[0] << ' ' << c.occupation_bound << ' ' << err << '\n';
  }
}
