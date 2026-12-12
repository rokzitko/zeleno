#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> w, widths;
  std::vector<zeleno::Complex> sigma;
  for (auto [x,r,i] : zeleno::read_table<double,double,double>("input.dat")) {
    w.push_back(x);
    sigma.emplace_back(r,i);
  }
  for (int j = 1; j <= 16; ++j) widths.push_back(j/64.);
  const auto linear = zeleno::scan_low_energy(w,sigma,widths,.001);
  const auto cubic = zeleno::scan_low_energy(w,sigma,widths,.001,zeleno::SlopeFit::cubic);
  for (size_t j = 0; j < widths.size(); ++j) {
    const auto a = linear.fits[j], b = cubic.fits[j];
    std::cout << std::setprecision(16) << widths[j] << ' ' << a.z << ' ' << b.z << ' '
              << a.damping << ' ' << b.rms_residual << '\n';
  }
  for (auto f : zeleno::diagnose_low_energy(w,sigma,.0625,.25,.005,.0015))
    std::cout << "# " << f.test << ": " << f.note << '\n';
}
