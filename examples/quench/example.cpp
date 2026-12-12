#include <zeleno/two_time.hpp>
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
  auto g = q.at(zeleno::pi/4);
  std::cout << std::setprecision(16) << g.moment(0).real() << ' ' << -g(0).imag()/zeleno::pi << '\n';
}
