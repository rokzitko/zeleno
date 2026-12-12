#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> e, a;
  for (auto [x,y] : zeleno::read_table<double,double>("input.dat")) {
    e.push_back(x);
    a.push_back(y);
  }
  const zeleno::Spectrum s(e,a);
  const auto iw = zeleno::matsubara_grid(64,16.);
  const auto g = s(iw);
  for (size_t j = 0; j < g.size(); ++j)
    std::cout << std::setprecision(16) << iw[j].imag() << ' ' << g[j].real() << ' '
              << g[j].imag() << ' ' << (iw[j]*g[j]).real() << '\n';
}
