#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> e, a;
  for (auto [x,y] : zeleno::read_table<double,double>("input.dat")) {
    e.push_back(x);
    a.push_back(y);
  }
  const zeleno::Spectrum dos(e,a);
  std::cout << "# sampled DOS mass " << dos.moment(0).real() << '\n';
  for (auto iw : zeleno::matsubara_grid(64,32.)) {
    const auto sigma = .16/iw, q = iw-sigma;
    const auto g = zeleno::semicircle(q);
    const auto delta = zeleno::hybridization(q,g).value;
    const auto weiss = 1./(iw-delta);
    if (std::abs(delta-g/4.) > 1e-14 || std::abs(zeleno::dyson(weiss,sigma).value-g) > 1e-14)
      return 1;
    const auto sampled = zeleno::lattice_hybridization(dos,q,3e-4).value;
    std::cout << std::setprecision(16) << iw.imag() << ' ' << g.imag() << ' ' << delta.imag()
              << ' ' << weiss.imag() << ' ' << (sampled-delta).imag() << '\n';
  }
}
