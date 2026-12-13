#include <zeleno/power_band.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  zeleno::Spectrum right;
  for (auto [gap,m,line] : zeleno::read_table<double,double,double>("input.dat")) {
    const zeleno::PowerBand edge(0,1.5,-.5,m);
    const zeleno::Spectrum layer = zeleno::Spectrum::from_bands({edge.as_band()});
    right = right+layer.shifted(gap)+zeleno::Spectrum::from_poles({{.25,line}});
  }
  const zeleno::Spectrum both = right+right.reflected();
  const zeleno::Spectrum s = both.merge_poles();
  const zeleno::Spectrum lines = s.only_poles();
  std::cout << std::setprecision(16) << s.bands().size() << ' '
            << s.continuum_support().size() << ' ' << lines.poles().size() << ' '
            << s.continuum(1.75).real() << ' ' << lines.broadened(0,.25).real() << '\n';
}
