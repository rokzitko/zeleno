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
  const auto z = zeleno::GF::frequency();
  const auto Sigma = .16/z;
  const double c = 2/zeleno::pi;
  const zeleno::GF H(zeleno::Spectrum::from_bands({{{-1,1},{c,c},.5,.5}}));
  const auto G = H(z-Sigma);
  const auto Delta = .25*G;
  const auto G0 = (G.inverse()+Sigma).inverse();
  std::cout << "# sampled DOS mass " << dos.moment(0).real() << '\n';
  for (auto iw : zeleno::matsubara_grid(64,32.)) {
    const auto sigma = .16/iw, q = iw-sigma;
    const auto g = G(iw), delta = Delta(iw), weiss = G0(iw);
    if (std::abs(g-zeleno::semicircle(q)) > 1e-14 ||
        std::abs(delta-zeleno::hybridization(q,g).value) > 2e-14 ||
        std::abs(zeleno::dyson(weiss,sigma).value-g) > 1e-14)
      return 1;
    const auto sampled = zeleno::lattice_hybridization(dos,q,3e-4).value;
    std::cout << std::setprecision(16) << iw.imag() << ' ' << g.imag() << ' ' << delta.imag()
              << ' ' << weiss.imag() << ' ' << (sampled-delta).imag() << '\n';
  }
}
