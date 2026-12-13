#include <zeleno/bath.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [g,n] : zeleno::read_table<double,int>("input.dat")) {
    const double c = g/zeleno::pi;
    const auto bath = zeleno::Spectrum::from_bands({{{-1,1},{c,c},.5,.5}});
    const auto p = zeleno::bound_states(0.,bath,1.,1+g).at(0);
    const auto line = zeleno::Spectrum::from_poles({p});

    std::vector<double> x,f;
    for (int j = 0; j <= n; ++j) {
      const double e = -std::cos(zeleno::pi*j/n);
      x.push_back(e);
      f.push_back(c/(g*g-(2*g-1)*e*e));
    }
    const auto band = zeleno::Spectrum::from_bands(
      {{x,f,.5,.5,zeleno::Interpolation::steffen}});
    const zeleno::Spectrum local = band+line+line.reflected();
    std::cout << std::setprecision(16) << g << ' ' << p.energy << ' '
              << p.weight.real() << ' ' << local.continuum_weight(-1,1).real()
              << ' ' << local.moment(0).real() << ' ' << local.moment(2).real() << '\n';
  }
}
