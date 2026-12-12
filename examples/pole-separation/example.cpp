#include <zeleno/bath.hpp>
#include <fstream>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  for (double s, v; input >> s >> v;) {
    const double e = std::hypot(s,v);
    const zeleno::Spectrum g({}, {}, {{-e,.5},{e,.5}});
    const std::vector<zeleno::Pole> sigma{{0.,s*s}};
    const auto rows = zeleno::separate_bath_poles(zeleno::bath_poles(g),sigma);
    const auto &r = rows.at(0);
    if (!r.bath && r.status != zeleno::PoleStatus::cancelled) return 1;
    std::cout << r.inverse.energy << ' ' << r.inverse.weight.real() << ' '
              << s*s << ' ' << (r.bath ? r.bath->weight.real() : 0.) << '\n';
  }
  return input.eof() ? 0 : 1;
}
