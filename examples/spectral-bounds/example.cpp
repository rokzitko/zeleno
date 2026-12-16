#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const zeleno::Spectrum right({1.,2.},{.5,.5});
  const auto host = right+right.reflected();
  const auto lines = zeleno::Spectrum::from_poles({{-.5,.4},{1.,.6}});
  for (auto [eta,count] : zeleno::read_table<double,int>("input.dat")) {
    const zeleno::Complex w(0,eta);
    const auto g = 1./(w-host(w));
    const auto b = zeleno::spectral_bounds(std::vector{eta},std::vector{g},1.,{},true);
    const auto iw = zeleno::matsubara_grid(count,8.);
    const auto n = zeleno::occupation_bounds(lines(iw),8.,.7,.4);
    if (b.pole.first > 2./3 || b.pole.second < 2./3) return 1;
    std::cout << std::setprecision(16) << eta << ' ' << b.pole.first << ' '
              << b.pole.second << ' ' << count << ' ' << n.first << ' ' << n.second << '\n';
  }
}
