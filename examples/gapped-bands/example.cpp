#include <zeleno/bath.hpp>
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
  const zeleno::Spectrum dos(energy,density);
  const auto poles = zeleno::bath_poles(dos);
  if (poles.size() != 1) return 1;
  const auto isolated = zeleno::bath_pole(dos,-.5,.5);
  if (!isolated || std::abs(isolated->weight-poles[0].weight) > 1e-13) return 1;
  const double variance = dos.moment_about(2,dos.moment(1).real()).real();
  const double weight = poles[0].weight.real();
  std::cout << std::setprecision(16) << poles[0].energy << ' '
            << weight << ' ' << variance-weight << '\n';
}
