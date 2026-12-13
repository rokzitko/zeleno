#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

zeleno::Complex square(zeleno::Complex w, double d, int n) {
  zeleno::Complex sum = 0.;
  for (int j = 0; j < n; ++j) {
    const double k = zeleno::pi*(j+.5)/n;
    sum += zeleno::chain(w+(d/2)*std::cos(k),d/2);
  }
  return sum/double(n);
}

int main() {
  const zeleno::Spectrum flat = zeleno::Spectrum::from_poles({{0.,1./3}});
  for (auto [omega,eta,n] : zeleno::read_table<double,double,int>("input.dat")) {
    const zeleno::Complex w(omega,eta);
    const auto dispersive = (2.*w/3.)*square(w*w-.5,.5,n);
    std::cout << std::setprecision(16) << omega << ' ' << eta;
    for (auto g : {zeleno::chain(w),square(w,1.,n),dispersive,flat(w)})
      std::cout << ' ' << -g.imag()/zeleno::pi;
    std::cout << '\n';
  }
}
