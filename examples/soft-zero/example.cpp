#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [r,h] : zeleno::read_table<double,double>("input.dat")) {
    const double c = (r+1)/2;
    const auto half = zeleno::Spectrum::from_bands({{{0.,1.},{c,c},r}});
    const auto s = half+half.reflected();
    const auto root = zeleno::embedded_zeros(s).at(0);
    const auto bath = zeleno::GF::frequency()-zeleno::GF(s).inverse();
    const double mass = bath.high_frequency(1)[2].real();
    const auto result = bath.decompose_adaptive().spectrum();
    if (std::abs(result.pole_weight(-.1,.1)-root.weight) > 1e-14 ||
        std::abs(result.moment(0)-mass) > 1e-5) return 1;
    std::cout << std::setprecision(16) << r << ' ' << root.weight << ' '
              << mass << ' ' << -h*bath(zeleno::Complex(0,h)).imag() << '\n';
  }
}
