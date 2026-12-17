#include <zeleno/spectral_fit.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> y, sd;
  std::vector<zeleno::Complex> g;
  std::vector<std::vector<zeleno::Complex>> basis(3);
  const auto table = zeleno::read_table<double,double,double,double>("input.dat");
  for (auto [x,re,im,s] : table) {
    y.push_back(x);
    sd.push_back(s);
    g.emplace_back(re,im);
    for (int j = 0; j < 3; ++j)
      basis[j].push_back(1./zeleno::Complex(1-j,x));
  }
  const auto fit = zeleno::fit_spectral_weights(basis,g,1.,sd);
  for (size_t i = 0; i < y.size(); ++i) {
    zeleno::Complex v = 0.;
    for (int j = 0; j < 3; ++j) v += fit.weights[j]*basis[j][i];
    std::cout << std::setprecision(16) << y[i] << ' ' << v.real() << ' '
              << v.imag() << ' ' << std::abs(v-g[i])/sd[i] << '\n';
  }
}
