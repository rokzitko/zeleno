#include <zeleno/dyson.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

zeleno::Spectrum square(int n) {
  std::vector<double> x, f;
  for (int j = 0; j <= n; ++j) {
    const double u = (1-std::cos(zeleno::pi*j/n))/2;
    double a = 1, b = u;
    for (int k = 0; k < 12; ++k) {
      const double next = (a+b)/2;
      b = std::sqrt(a*b);
      a = next;
    }
    x.push_back(u);
    f.push_back(j ? 1/(zeleno::pi*a*std::log(4/u)) : 2/(zeleno::pi*zeleno::pi));
  }
  zeleno::Band saddle(x,f,0,0,zeleno::Interpolation::steffen);
  saddle.left_log = 1;
  for (double &v : f) v *= std::log(4.);
  const auto right = zeleno::Spectrum::from_bands(
    {saddle,{x,f,0,0,zeleno::Interpolation::steffen}});
  return right + right.reflected();
}

int main() {
  const zeleno::Spectrum dos = square(2048);
  std::cout << std::setprecision(16) << "# moments " << dos.moment(0).real()
            << ' ' << dos.moment(2).real() << '\n';
  for (auto [w] : zeleno::read_table<double>("input.dat")) {
    const auto g = dos(w);
    const auto delta = zeleno::hybridization(w,g).value;
    std::cout << w << ' ' << dos.continuum(w).real() << ' ' << g.real()
              << ' ' << -delta.imag() << '\n';
  }
}
