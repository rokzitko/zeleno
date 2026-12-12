#include <zeleno/nrg.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<std::vector<zeleno::Pole>> runs(2);
  int j;
  for (double e, w; input >> j >> e >> w;) runs.at(j-1).push_back({e,w});
  if (!input.eof() || runs[0].empty() || runs[1].empty()) return 1;
  const auto poles = zeleno::z_average(runs);
  const std::vector<double> x{-.2,-.05,0.,.05,.1,.2};
  const auto peak = zeleno::nrg_broaden(poles,x,.4,.1,zeleno::Crossover::peak);
  const auto out = zeleno::nrg_broaden(poles,x,.4,.1,zeleno::Crossover::output);
  for (size_t i = 0; i < x.size(); ++i)
    std::cout << std::setprecision(16) << x[i] << ' ' << peak[i].real() << ' ' << out[i].real() << '\n';
}
