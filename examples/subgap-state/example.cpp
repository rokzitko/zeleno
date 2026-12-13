#include <zeleno/bath.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto [t,u,n] = zeleno::read_table<double,double,int>("input.dat").at(0);
  const double a = u-t, b = u+t;
  std::vector<double> x,f;
  for (int i = 0; i <= n; ++i) {
    const double e = a+(b-a)*i/n;
    x.push_back(e);
    f.push_back(std::sqrt((e+a)*(b+e))/(2*zeleno::pi*e));
  }
  const zeleno::Spectrum right = zeleno::Spectrum::from_bands(
    {{x,f,.5,.5,zeleno::Interpolation::steffen}});
  const auto bath = right+right.reflected();
  const auto states = zeleno::bound_states(0.,bath,-a,a);
  const zeleno::Spectrum local = bath*(1/(u*u))+zeleno::Spectrum::from_poles(states);
  const auto [lo,hi] = local.continuum_gaps().at(0);
  std::cout << std::setprecision(16) << local.poles_in(lo,hi).at(0).energy << ' '
            << local.pole_weight(lo,hi).real() << ' '
            << local.without_poles().moment(0).real() << ' ' << local.moment(0).real() << '\n';
}
