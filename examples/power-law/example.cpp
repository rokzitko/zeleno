#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto scales = zeleno::read_table<double>("input.dat");
  std::cout << std::setprecision(16);
  for (double r : {-.5, 0., .5}) {
    const double c = (1+r)/2;
    const zeleno::Spectrum right = zeleno::Spectrum::from_bands({{{0,1},{c,c},r}});
    const zeleno::Spectrum dos = right + right.reflected();
    for (auto [x] : scales) {
      const auto g = dos(x);
      std::cout << r << ' ' << x << ' ' << dos.weight(-x,x).real() << ' '
                << dos.broadened(0,x).real() << ' ' << g.real() << ' ' << g.imag() << '\n';
    }
  }
}
