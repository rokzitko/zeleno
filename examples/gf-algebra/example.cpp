#include <zeleno/gf.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto [ed,eb,v2] = zeleno::read_table<double,double,double>("input.dat").at(0);
  const auto z = zeleno::GF::frequency();
  const auto delta = v2/(z-eb);
  const zeleno::GF G = (z-ed-delta).inverse();
  const zeleno::GF local = G.decompose();
  const zeleno::GF bath = z-ed-local.inverse();
  const auto tail = bath.high_frequency(1);
  const auto real = G.to_real({-1.,0.,1.},.125);
  const auto iw = G.to_iw(4,8.);
  if (std::abs(iw.values()[4]-G(zeleno::Complex(0,zeleno::pi/8))) > 1e-14 ||
      std::abs(real.values()[1]-local(zeleno::Complex(0,.125))) > 1e-14) return 1;
  std::cout << std::setprecision(16);
  for (const auto &p : local.spectrum().poles())
    std::cout << p.energy << ' ' << p.weight.real() << '\n';
  const auto explicit_bath = bath.decompose();
  const auto &p = explicit_bath.spectrum().poles().at(0);
  std::cout << p.energy << ' ' << p.weight.real() << '\n';
  std::cout << "# high-frequency bath weight " << tail[2].real() << '\n';
}
