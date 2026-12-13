#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [e,w] : zeleno::read_table<double,double>("input.dat")) {
    const zeleno::Spectrum positive({e-w,e+w},{.05/w,.05/w});
    const zeleno::Spectrum host({1,2},{.4,.4});
    const zeleno::Spectrum right = host+positive;
    const zeleno::Spectrum s = right+right.reflected();
    double gap = 0;
    for (auto [a,b] : s.gaps()) if (a < 0 && b > 0) gap = b-a;
    std::cout << std::setprecision(16) << w << ' ' << s.support().size() << ' '
              << gap << ' ' << s.continuum(0).real() << ' ' << s.weight(-1,1).real() << '\n';
  }
}
