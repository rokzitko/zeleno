#include <zeleno/spectrum.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> energy;
  std::vector<zeleno::Complex> density;
  for (double e, a; input >> e >> a;) {
    energy.push_back(e);
    density.push_back(a);
  }
  if (!input.eof() || energy.empty()) return 1;
  zeleno::Spectrum s(energy, density, {}, zeleno::Interpolation::steffen);
  const double z = 1e14;
  const auto tail = s.tail({0.,5.}, 8);
  std::cout << std::setprecision(16) << s.moment(0).real() << ' ' << s.moment(2).real()
            << ' ' << z*z*s.weighted(z,1).real() << '\n'
             << s({0.,1.}).imag() << ' ' << tail.value.imag() << ' ' << tail.truncation_bound << '\n';
  std::cout << "# H1 about 0.5: " << s.weighted_about({0.,1.},1,.5) << '\n';
}
