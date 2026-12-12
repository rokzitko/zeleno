#include <zeleno/estimators.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Complex;
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> w;
  std::vector<Complex> g, f, c, ratio;
  for (double x; input >> x;) {
    w.push_back(x);
    f.push_back(1./Complex(x-1,.1));
    g.push_back(.5/Complex(x+1,.3)+.5*f.back());
    c.push_back(2.*f.back());
    ratio.push_back(f.back()/g.back());
  }
  if (!input.eof() || w.size() < 3) return 1;
  const auto r = zeleno::compare_self_energy(w,1.,g,f,f,c,.01);
  for (const auto *s : {&r.ratio,&r.symmetric}) {
    double minimum = -s->corrected[0].imag();
    for (auto v : s->corrected) minimum = std::min(minimum,-v.imag());
    std::cout << std::setprecision(16) << s->violations << ' ' << s->clipped << ' '
              << s->minimum_damping << ' ' << minimum << '\n';
  }
  const auto sp = zeleno::spectral_self_energy(w,1.,g,f,c,{},0.,
    zeleno::Interpolation::linear,zeleno::KKEndpoint::subtracted);
  const auto sym = zeleno::improved_self_energy(1.,g[2],f[2],f[2],c[2]);
  std::cout << "# worst ratio frequency: " << zeleno::scan_self_energy(w,ratio).frequency << '\n';
  std::cout << "# damping at zero: " << -sym.imag() << ' ' << -sp.raw[2].imag() << '\n';
}
