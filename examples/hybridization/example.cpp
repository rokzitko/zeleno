#include <zeleno/diagnostics.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<zeleno::Pole> poles;
  for (const auto &[e,p] : zeleno::read_table<double,double>("input.dat")) poles.push_back({e,p});
  const zeleno::Spectrum dos = zeleno::Spectrum::from_poles(poles);
  const std::vector<double> omega{1.,10.,1e12};
  std::vector<zeleno::DysonResult> direct;
  for (double w : omega) {
    const zeleno::Complex z(0,w);
    const auto d = zeleno::lattice_hybridization(dos,z).value;
    std::cout << std::setprecision(16) << w << ' ' << w*w*d.real() << ' ' << -w*d.imag() << '\n';
    direct.push_back(zeleno::hybridization(z+0.5,dos(z)));
  }
  const auto report = zeleno::diagnose_cancellation(omega,direct,1e8);
  std::cout << "# Sampled bath at " << *report[0].frequency << ": " << report[0].note << '\n';
}
