#include <zeleno/hilbert.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> x{-1.,1.};
  std::vector<zeleno::Complex> a{.5,.5};
  if (zeleno::band_root(-2.,1.).real() >= 0.) return 1;
  for (double w; input >> w;) {
    const zeleno::Complex z(0,w);
    std::cout << std::setprecision(16) << w << ' ' << -zeleno::semicircle(z).imag()
              << ' ' << -zeleno::chain(z).imag() << ' ' << -zeleno::hilbert(x,a,z).imag() << '\n';
  }
  return !input.eof();
}
