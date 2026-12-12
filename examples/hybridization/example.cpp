#include <zeleno/diagnostics.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<zeleno::Pole> poles;
  for (double e, p; input >> e >> p;) poles.push_back({e,p});
  if (!input.eof() || poles.empty()) return 1;
  const zeleno::Spectrum dos({}, {}, poles);
  const std::vector<double> omega{1.,10.,1e12};
  std::vector<zeleno::DysonResult> direct;
  for (double w : omega) {
    const zeleno::Complex z(0,w);
    const auto d = zeleno::lattice_hybridization(dos,z).value;
    std::cout << std::setprecision(16) << w << ' ' << w*w*d.real() << ' ' << -w*d.imag() << '\n';
    direct.push_back(zeleno::hybridization(z+0.5,dos(z)));
  }
  const auto report = zeleno::diagnose_cancellation(omega,direct,1e8);
  std::cout << "# Worst direct subtraction at " << *report[0].frequency << '\n';
}
