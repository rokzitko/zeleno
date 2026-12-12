#include <zeleno/diagnostics.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Complex;
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> w;
  std::vector<Complex> g;
  const Complex sigma(0,-.5);
  for (double x; input >> x;) {
    const auto g0 = 1./Complex(x,.5);
    w.push_back(x);
    g.push_back(zeleno::dyson(g0,sigma).value);
    if (std::abs(zeleno::self_energy(g0,g.back()).value-sigma) > 1e-13) return 1;
  }
  if (!input.eof() || w.empty()) return 1;
  for (double shift : {0.,.25,.5}) {
    std::vector<Complex> lesser, greater;
    for (size_t j = 0; j < w.size(); ++j) {
      const auto f = zeleno::fermi(w[j]-shift,.25);
      const Complex d(0,2*g[j].imag());
      lesser.push_back(-f*d);
      greater.push_back((1-f)*d);
    }
    std::cout << std::setprecision(16) << shift;
    for (const auto &r : zeleno::diagnose_fdt(w,g,lesser,greater,.25)) std::cout << ' ' << *r.value;
    std::cout << '\n';
  }
}
