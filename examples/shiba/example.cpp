#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [d,alpha,cutoff,n] : zeleno::read_table<double,double,double,int>("input.dat")) {
    const double a = alpha*alpha, e = d*(1-a)/(1+a), w = 2*alpha*d/((1+a)*(1+a));
    std::vector<double> x,f;
    for (int i = 0; i <= n; ++i) {
      const double v = d+(cutoff-d)*i/n;
      x.push_back(v);
      f.push_back(std::sqrt(v+d)/(2*zeleno::pi)*(1/(v-d+a*(v+d))+1/(v+d+a*(v-d))));
    }
    const zeleno::Spectrum band = zeleno::Spectrum::from_bands({{x,f,.5}});
    const zeleno::Spectrum up = band+band.reflected()+zeleno::Spectrum::from_poles({{e,w}});
    const zeleno::Spectrum s = (.5*(up+up.reflected())).merge_poles();
    std::cout << std::setprecision(16) << alpha << ' ' << e << ' ' << w << ' '
              << s.poles().size() << ' ' << s.pole_weight(-d,d).real() << ' '
              << s.continuum(1.5).real() << '\n';
  }
}
