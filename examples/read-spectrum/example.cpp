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
  for (auto f : zeleno::diagnose_fermion(s,1e-8,1./3))
    if (f.status != zeleno::Status::pass) {
      std::cerr << f.test << ": " << f.note << '\n';
      return 1;
    }
  for (int j = 0; j <= 32; ++j) {
    const double t = j/64.;
    std::cout << std::setprecision(16) << t << ' ' << s.occupation(t).real() << ' '
              << s.moment(0).real() << ' ' << s.moment(1).real() << '\n';
  }
}
