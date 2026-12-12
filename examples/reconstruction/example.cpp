#include <zeleno/reconstruction.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<zeleno::Pole> poles;
  std::vector<double> sd;
  for (double e, w, err; input >> e >> w >> err;) {
    poles.push_back({e,w});
    sd.push_back(err);
  }
  const zeleno::Spectrum raw({}, {}, poles);
  const auto fit = zeleno::reconstruct_spectrum(raw,std::array{1.,0.},sd,1e-14);
  for (size_t i = 0; i < poles.size(); ++i) {
    const auto p = fit.spectrum.poles()[i];
    std::cout << std::setprecision(16) << p.energy << ' ' << p.weight.real()
              << ' ' << (p.weight-poles[i].weight).real()/sd[i] << '\n';
  }
}
