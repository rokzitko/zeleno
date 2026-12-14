#include <zeleno/gf.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<zeleno::Band> bands;
  for (auto [l,r,y] : zeleno::read_table<double,double,double>("input.dat"))
    bands.emplace_back(std::vector{l,r},std::vector{y,y});
  const auto dos = zeleno::Spectrum::from_bands(std::move(bands));
  const double mu = .35, ed = dos.moment(1).real();
  const auto z = zeleno::GF::frequency();
  const zeleno::GF H(dos);
  const auto Sigma = .1+.16/z;
  const auto q = z+mu-Sigma;
  const zeleno::GF G = H(q);
  const auto Delta = q-ed-G.inverse();
  const auto G0 = (G.inverse()+Sigma).inverse();
  std::cout << std::setprecision(16);
  for (auto iw : zeleno::matsubara_grid(8,16.)) {
    const auto g = G(iw), d = Delta(iw), w = G0(iw);
    if (std::abs(d-zeleno::lattice_hybridization(dos,q(iw)).value) > 2e-14) return 1;
    std::cout << iw.imag() << ' ' << g.real() << ' ' << g.imag() << ' '
              << d.real() << ' ' << d.imag() << ' ' << w.imag() << '\n';
  }
}
