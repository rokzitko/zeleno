#include <zeleno/analysis.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> w, off;
  std::vector<zeleno::Complex> sigma, samples;
  for (const auto &[x,re,im] : zeleno::read_table<double,double,double>("input.dat")) {
    w.push_back(x);
    sigma.emplace_back(re,im);
    if (x != 0.) {
      off.push_back(x);
      samples.emplace_back(re,im);
    }
  }
  const auto report = zeleno::diagnose_low_energy(w,sigma,.1,.2,.01,1e-4);
  const auto inner = zeleno::low_energy(w,sigma,.1);
  std::cout << std::setprecision(16) << inner.z << ' ' << inner.damping << '\n';
  std::cout << "# unresolved: " << (report[1].status == zeleno::Status::inconclusive) << '\n';
  const auto scan = zeleno::scan_low_energy(w,sigma,std::vector{.05,.1,.2},.01);
  if (scan.selected) std::cout << "# selected half-width: " << scan.selected->half_width << '\n';
  const auto secant = zeleno::low_energy_secant(off,samples);
  std::cout << "# no zero sample: " << secant.z << ' ' << secant.damping << '\n';
}
