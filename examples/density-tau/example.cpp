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
  std::vector<std::vector<zeleno::Complex>> curves;
  for (double beta : {4.,16.}) {
    std::vector<double> tau;
    for (int j = 0; j <= 128; ++j) tau.push_back(beta*j/128);
    const auto g = s.imaginary_time(tau,beta);
    if (zeleno::diagnose_jump(g.front(),g.back(),1.)[0].status != zeleno::Status::pass) return 1;
    if (std::abs(g.back()+s.occupation(1/beta)) > 1e-10) return 1;
    curves.push_back(g);
  }
  for (int j = 0; j <= 128; ++j)
    std::cout << std::setprecision(16) << j/128. << ' ' << curves[0][j].real() << ' '
              << curves[1][j].real() << '\n';
}
