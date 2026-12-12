#include <zeleno/zeleno.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  double u, beta;
  int count;
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  if (!(input >> u >> beta >> count) || count < 1) return 1;
  zeleno::Spectrum s({}, {}, {{-u/2, 0.5}, {u/2, 0.5}});
  std::vector<zeleno::Complex> g;
  for (int n = -count; n < count; ++n) g.push_back(s({0,zeleno::matsubara(n,beta)}));
  std::cout << std::setprecision(16) << g[count].imag() << ' ' << s.imaginary_time(beta/2,beta).real()
            << ' ' << zeleno::iw_to_tau(g,beta,0,1).real() << '\n';
}
