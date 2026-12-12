#include <zeleno/bath.hpp>
#include <zeleno/uncertainty.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<std::vector<zeleno::Complex>> bins;
  for (double p, m; input >> p >> m;) bins.push_back({p,m});
  if (!input.eof() || bins.size() < 2) return 1;
  const auto pole = zeleno::jackknife([](const auto &mean) {
    const double p = mean[0].real(), m = mean[1].real();
    const zeleno::Spectrum s({}, {}, {{m-1,p},{m+1,1-p}});
    const auto level = zeleno::bath_pole(s,-.5,.5);
    if (!level) throw std::runtime_error("Lost the pole in the specified gap");
    return std::vector<zeleno::Complex>{level->energy,level->weight};
  },bins);
  const double n = bins.size();
  double x = 0, r = 0, covariance = 0;
  for (const auto &pair : pole.replicas) {
    x += pair[0].real()/n;
    r += pair[1].real()/n;
  }
  for (const auto &pair : pole.replicas)
    covariance += (pair[0].real()-x)*(pair[1].real()-r)*(n-1)/n;
  std::cout << std::setprecision(16) << pole.value[0].real() << ' ' << pole.value[1].real()
            << ' ' << pole.error[0] << ' ' << pole.error[1] << ' ' << covariance << '\n';
}
