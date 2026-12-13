#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const double c = 2/std::pow(zeleno::pi,3), l = std::log(8.);
  const double background = c*(l*l-zeleno::pi*zeleno::pi/4);
  zeleno::Band square({0,1},{c,c}), logterm({0,1},{2*c*l,2*c*l});
  square.left_log = 2;
  logterm.left_log = 1;
  const auto positive = zeleno::Spectrum::from_bands(
    {square,logterm,{{0,1},{background,background}}});
  const zeleno::Spectrum peak = (positive + positive.reflected()).restrict(-.01,.01);
  for (auto [h] : zeleno::read_table<double>("input.dat")) {
    const double weight = peak.weight(-h,h).real();
    std::cout << std::setprecision(16) << h << ' ' << peak.continuum(h).real()
              << ' ' << weight << ' ' << weight/(2*h) << '\n';
  }
}
