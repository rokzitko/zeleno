#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [e,w,m] : zeleno::read_table<double,double,double>("input.dat")) {
    const zeleno::Spectrum host({1,2},{.5-m,.5-m});
    const zeleno::Spectrum band({e-w,e+w},{m/(2*w),m/(2*w)});
    const zeleno::Spectrum right = host+band;
    const zeleno::Spectrum s = right+right.reflected();
    const auto inside = s.restrict(0,1);
    std::cout << std::setprecision(16) << w << ' ' << s.continuum_weight(-1,1).real()
              << ' ' << inside.moment(2).real()/m << ' '
              << -inside(zeleno::Complex(e,.25)).imag() << '\n';
  }
}
