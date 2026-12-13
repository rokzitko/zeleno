#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [m,n] : zeleno::read_table<double,int>("input.dat")) {
    const double b = std::hypot(m,1.);
    std::vector<double> x,upper,lower;
    for (int j = 0; j <= n; ++j) {
      const double e = m+(b-m)*(1-std::cos(zeleno::pi*j/n))/2;
      const double c = 1/(zeleno::pi*std::sqrt(b+e));
      x.push_back(e);
      upper.push_back(c*std::sqrt(e+m));
      lower.push_back(c/std::sqrt(e+m));
    }
    const auto cubic = zeleno::Interpolation::steffen;
    const auto conduction = zeleno::Spectrum::from_bands({{x,upper,-.5,-.5,cubic}});
    const auto valence = zeleno::Spectrum::from_bands({{x,lower,.5,-.5,cubic}});
    const zeleno::Spectrum s = conduction+valence.reflected();
    const auto [lo,hi] = s.gaps().at(0);
    std::cout << std::setprecision(16) << m << ' ' << hi-lo << ' '
              << s.occupation(0.).real() << ' ' << s.moment(0).real() << ' '
              << s.moment(1).real() << ' ' << s(0.).real() << '\n';
  }
}
