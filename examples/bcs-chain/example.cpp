#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [gap,edge,n] : zeleno::read_table<double,double,int>("input.dat")) {
    std::vector<double> x,f;
    for (int i = 0; i <= n; ++i) {
      const double e = gap+(edge-gap)*i/n;
      x.push_back(e);
      f.push_back(e/(zeleno::pi*std::sqrt((e+gap)*(e+edge))));
    }
    const zeleno::Spectrum right = zeleno::Spectrum::from_bands(
      {{x,f,-.5,-.5,zeleno::Interpolation::steffen}});
    const auto s = right+right.reflected();
    std::cout << std::setprecision(16) << n << ' ' << s.moment(0).real() << ' '
              << s(zeleno::Complex(0,1)).imag() << ' ' << s(.5).real() << ' '
              << s(1.5).imag() << '\n';
  }
}
