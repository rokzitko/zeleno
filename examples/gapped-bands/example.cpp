#include <zeleno/distance.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> energy;
  std::vector<zeleno::Complex> density;
  for (const auto &[e,a] : zeleno::read_table<double,double>("input.dat")) {
    energy.push_back(e);
    density.push_back(a);
  }
  const zeleno::Spectrum dos(energy,density);
  const auto poles = zeleno::bath_poles(dos);
  if (poles.size() != 1) return 1;
  const auto isolated = zeleno::bath_pole(dos,-.5,.5);
  if (!isolated || std::abs(isolated->weight-poles[0].weight) > 1e-13) return 1;
  const double variance = dos.moment_about(2,dos.moment(1).real()).real();
  const double weight = poles[0].weight.real();
  const zeleno::GF delta = zeleno::GF::frequency()-zeleno::GF(dos).inverse();
  std::vector<double> grid;
  for (int j = -2048; j <= 2048; ++j) grid.push_back(j/1024.);
  const auto bath = delta.decompose(grid);
  if (std::abs(bath.spectrum().moment(0)-variance) > 2e-5) return 1;
  const zeleno::Spectrum dense = dos.regrid(grid);
  if (dense.simplify().grid().size() != 4) return 1;
  const auto adaptive = delta.decompose_adaptive();
  const std::vector<zeleno::Complex> mesh{{0,.5},{0,1.}};
  if (zeleno::gf_distance(delta,adaptive,mesh) > 1e-6) return 1;
  const zeleno::Spectrum &s = adaptive.spectrum();
  const auto sum = dos.integrate([](double e) { return e*e; });
  if (std::abs(s.refine().moment(0)-sum) > 2e-6) return 1;
  std::cout << "# integrated bath " << bath.spectrum().moment(0).real() << '\n';
  std::cout << std::setprecision(16) << poles[0].energy << ' '
            << weight << ' ' << variance-weight << '\n';
}
