#include <zeleno/diagnostics.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<zeleno::Transition> terms;
  for (double x, omega, w; input >> x >> omega >> w;) terms.push_back({x,omega,w});
  if (!input.eof() || terms.empty()) return 1;
  zeleno::Quench q(terms);
  const zeleno::Spectrum g = q.at(zeleno::pi/4);
  if (zeleno::diagnose_quench(q,zeleno::pi/4)[0].status != zeleno::Status::pass) return 1;
  if (std::abs(q.retarded(zeleno::pi/4,zeleno::pi/4)+zeleno::Complex(0,1)) > 1e-13) return 1;
  std::cout << std::setprecision(16) << g.moment(0).real() << ' ' << -g(0).imag()/zeleno::pi << '\n';
  std::cout << "# time average at zero: " << -q.time_average()(0).imag()/zeleno::pi << '\n';
}
