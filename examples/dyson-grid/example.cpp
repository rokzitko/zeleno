#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> w;
  std::vector<zeleno::Complex> g0, g;
  for (auto [x,a,b] : zeleno::read_table<double,double,double>("input.dat")) {
    w.push_back(x);
    g0.emplace_back(0,a);
    g.emplace_back(0,b);
  }
  const auto sigma = zeleno::self_energy(g0,g);
  const auto report = zeleno::diagnose_cancellation(w,sigma,1e8);
  std::cout << "# At " << *report[0].frequency << ": " << report[0].note << '\n';
  const auto back = zeleno::dyson(g0,sigma.value);
  for (size_t j = 0; j < w.size(); ++j) {
    if (std::abs(back.value[j]/g[j]-1.) > 1e-14) return 1;
    const double y = sigma.value[j].imag();
    std::cout << std::setprecision(16) << w[j] << ' ' << y << ' '
              << std::log10(sigma.cancellation[j]) << ' ' << 1+w[j]*y << ' '
              << zeleno::attainable_digits(sigma.cancellation[j]) << '\n';
  }
}
