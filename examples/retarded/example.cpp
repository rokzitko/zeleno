#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> e, a, w;
  for (auto [x,y] : zeleno::read_table<double,double>("input.dat")) {
    e.push_back(x);
    a.push_back(y);
  }
  const zeleno::Spectrum s(e,a);
  for (int j = -256; j <= 384; ++j) w.push_back(j/128.);
  const auto g = s(w);
  for (size_t j = 0; j < w.size(); ++j) {
    const double y = s.continuum(w[j]).real();
    if (std::abs(y+g[j].imag()/zeleno::pi) > 1e-14) return 1;
    std::cout << std::setprecision(16) << w[j] << ' ' << y << ' '
              << g[j].real() << ' ' << g[j].imag() << '\n';
  }
}
