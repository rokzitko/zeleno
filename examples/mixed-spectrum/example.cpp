#include <zeleno/diagnostics.hpp>
#include <zeleno/table.hpp>
#include <iostream>

int main() {
  std::vector<double> energy;
  std::vector<zeleno::Complex> density;
  for (const auto &[e,a] : zeleno::read_table<double,double>("input.dat")) {
    energy.push_back(e);
    density.push_back(a);
  }
  zeleno::Spectrum s(energy, density, {{-3, 0.2}, {3, 0.3}});
  std::cout << s.moment(0).real() << ' ' << s.moment(1).real() << ' ' << s.occupation(0).real() << '\n';
  std::cout << "# regular density at the lower pole: " << s.continuum(-3).real() << '\n';
  for (const auto &f : zeleno::diagnose_fermion(s,1e-8,.3,0.,.45))
    if (f.status != zeleno::Status::pass) return 1;
}
