#include <zeleno/zeleno.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  double e, beta;
  int n, steps;
  while (input >> e >> beta >> n >> steps) {
    if (n < 1 || steps < 1) return 1;
    zeleno::Spectrum s({}, {}, {{e,1.}});
    std::vector<double> tau;
    std::vector<zeleno::Complex> gt, gi, moments{1.,e,e*e,e*e*e};
    for (int j = 0; j <= steps; ++j) {
      tau.push_back(beta*(double(j)/steps));
      gt.push_back(s.imaginary_time(tau.back(),beta));
    }
    if (zeleno::diagnose_jump(gt.front(),gt.back(),1.)[0].status != zeleno::Status::pass) return 1;
    for (int j = -n; j < n; ++j) gi.push_back(1./zeleno::Complex(-e,zeleno::matsubara(j,beta)));
    const auto two = zeleno::iw_to_tau(gi,beta,0.,1.,e);
    const auto four = zeleno::iw_to_tau_moments(gi,beta,0.,moments);
    std::cout << std::setprecision(16) << n << ' ' << std::abs(zeleno::tau_to_iw(tau,gt,0)-gi[n])
              << ' ' << std::abs(two-gt.front()) << ' ' << std::abs(four-gt.front()) << '\n';
  }
  return !input.eof();
}
