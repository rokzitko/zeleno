#include <zeleno/diagnostics.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<zeleno::Transition> terms;
  for (const auto &[x,omega,w] : zeleno::read_table<double,double,double>("input.dat")) terms.push_back({x,omega,w});
  zeleno::Quench q(terms);
  const zeleno::Spectrum g = q.at(zeleno::pi/4);
  if (zeleno::diagnose_quench(q,zeleno::pi/4)[0].status != zeleno::Status::pass) return 1;
  if (std::abs(q.retarded(zeleno::pi/4,zeleno::pi/4)+zeleno::Complex(0,1)) > 1e-13) return 1;
  std::cout << std::setprecision(16) << g.moment(0).real() << ' ' << -g(0).imag()/zeleno::pi << '\n';
  std::cout << "# time average at zero: " << -q.time_average()(0).imag()/zeleno::pi << '\n';
}
