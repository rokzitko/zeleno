#include <zeleno/hilbert.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> x{-1.,1.};
  std::vector<zeleno::Complex> a{.5,.5};
  if (zeleno::band_root(-2.,1.).real() >= 0.) return 1;
  for (const auto &[w] : zeleno::read_table<double>("input.dat")) {
    const zeleno::Complex z(0,w);
    std::cout << std::setprecision(16) << w << ' ' << -zeleno::semicircle(z).imag()
              << ' ' << -zeleno::chain(z).imag() << ' ' << -zeleno::hilbert(x,a,z).imag() << '\n';
  }
}
