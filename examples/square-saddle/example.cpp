#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const double c = 2/(zeleno::pi*zeleno::pi);
  for (auto [x,n] : zeleno::read_table<double,int>("input.dat")) {
    std::vector<double> u,f;
    for (int j = 0; j <= n; ++j) {
      const double v = std::pow(x,(1+std::cos(zeleno::pi*j/n))/2);
      u.push_back(v);
      f.push_back(c/std::sqrt((1+v)*(v+x)));
    }
    const zeleno::Spectrum integrand = zeleno::Spectrum::from_bands(
      {{u,f,-.5,-.5,zeleno::Interpolation::steffen}});
    std::cout << std::setprecision(16) << x << ' ' << integrand.moment(0).real()
              << ' ' << c*std::log(4/x) << '\n';
  }
}
