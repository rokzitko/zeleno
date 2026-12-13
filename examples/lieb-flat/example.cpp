#include <zeleno/spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

zeleno::Spectrum lieb(int n) {
  const double v = 1/std::sqrt(2.);
  std::vector<zeleno::Band> bands;
  for (auto [lo,hi] : {zeleno::Interval{0,v},zeleno::Interval{v,1}}) {
    std::vector<double> e, f, background;
    for (int j = 0; j <= n; ++j) {
      const double t = (1-std::cos(zeleno::pi*j/n))/2;
      const double u = lo*(1-t)+hi*t, x = 2*std::abs(u-v)*(u+v);
      double a = 1, b = x;
      for (int k = 0; k < 12; ++k) {
        const double next = (a+b)/2;
        b = std::sqrt(a*b);
        a = next;
      }
      e.push_back(u);
      f.push_back(4*u/(3*zeleno::pi)*(x ? 1/(a*std::log(4/x)) : 2/zeleno::pi));
      background.push_back(f.back()*std::log(2/((hi-lo)*(u+v))));
    }
    bands.emplace_back(e,f,0,0,zeleno::Interpolation::steffen);
    bands.back().left_log = lo == v;
    bands.back().right_log = hi == v;
    bands.emplace_back(e,background,0,0,zeleno::Interpolation::steffen);
  }
  const auto upper = zeleno::Spectrum::from_bands(bands);
  return upper + upper.reflected() + zeleno::Spectrum::from_poles({{0,1./3}});
}

int main() {
  const zeleno::Spectrum dos = lieb(1024), mobile = dos.without_poles();
  std::cout << std::setprecision(16) << "# moments " << dos.moment(0).real()
            << ' ' << dos.moment(2).real() << '\n';
  for (auto [t] : zeleno::read_table<double>("input.dat")) {
    const double beta = 1/t, w = zeleno::pi*t;
    std::cout << t << ' ' << -mobile.imaginary_time(beta/2,beta).real()
              << ' ' << -dos.imaginary_time(beta/2,beta).real()
              << ' ' << -w*dos(zeleno::Complex(0,w)).imag() << '\n';
  }
}
