#include <zeleno/zeleno.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<zeleno::Pole> lines;
  for (double e, w; input >> e >> w;) lines.push_back({e,w});
  if (!input.eof() || lines.empty()) return 1;
  std::vector<double> x;
  for (int j = -6; j <= 6; ++j) x.push_back(j/4.);
  const zeleno::Complex z(0,.5);
  const auto a = zeleno::broaden(lines,x,.5);
  const zeleno::Spectrum s(x,a);
  const double ref = -s(z).imag();
  const auto bins = zeleno::bin_poles(lines,x);
  const zeleno::Spectrum binned(x,zeleno::broaden(bins,x,.5));
  const zeleno::Spectrum cubic(x,a,{},zeleno::Interpolation::steffen);
  const zeleno::Spectrum wider(x,zeleno::broaden(lines,x,.65));
  const std::vector<zeleno::Complex> c{0.,0.,a.back()*x.back()*x.back()};
  const auto tail = zeleno::completed_transform(s,z,c);
  std::cout << std::setprecision(16) << ref << ' ' << -binned(z).imag()-ref
            << ' ' << -cubic(z).imag()-ref << ' ' << -wider(z).imag()-ref
            << ' ' << -tail.value.imag()-ref << '\n';
}
