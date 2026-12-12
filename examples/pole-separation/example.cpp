#include <zeleno/bath.hpp>
#include <zeleno/table.hpp>
#include <iostream>

int main() {
  for (const auto &[s,v] : zeleno::read_table<double,double>("input.dat")) {
    const double e = std::hypot(s,v);
    const zeleno::Spectrum g({}, {}, {{-e,.5},{e,.5}});
    const std::vector<zeleno::Pole> sigma{{0.,s*s}};
    const auto rows = zeleno::separate_bath_poles(zeleno::bath_poles(g),sigma);
    const auto &r = rows.at(0);
    if (!r.bath && r.status != zeleno::PoleStatus::cancelled) return 1;
    std::cout << r.inverse.energy << ' ' << r.inverse.weight.real() << ' '
              << s*s << ' ' << (r.bath ? r.bath->weight.real() : 0.) << '\n';
  }
}
