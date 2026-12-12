#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<zeleno::Pole> poles;
  for (auto [e,m] : zeleno::read_table<double,double>("input.dat")) poles.push_back({e,m});
  std::vector<double> w;
  for (int j = -512; j <= 512; ++j) w.push_back(j/256.);
  using zeleno::Kernel;
  const auto a = zeleno::broaden(poles,w,.08,Kernel::gaussian);
  const auto b = zeleno::broaden(poles,w,.08,Kernel::lorentzian);
  const auto c = zeleno::broaden(poles,w,.22,Kernel::log_gaussian);
  for (auto y : {&a,&b,&c})
    std::cout << "# mass " << zeleno::Spectrum(w,*y).moment(0).real() << '\n';
  for (size_t j = 0; j < w.size(); ++j)
    std::cout << std::setprecision(16) << w[j] << ' ' << a[j].real() << ' '
              << b[j].real() << ' ' << c[j].real() << '\n';
}
