#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [e,u,w,t] : zeleno::read_table<double,double,double,double>("input.dat")) {
    const auto a = zeleno::Spectrum::from_poles({{e,1}});
    const auto b = zeleno::Spectrum::from_poles({{w,1},{-w,-1}});
    const auto ph = zeleno::particle_hole(a,a,t);
    const auto pp = zeleno::particle_pair(a,a,t);
    const auto sigma = zeleno::second_order(a,a,a,u,t);
    const auto mixed = zeleno::fermion_boson(a,b,t);
    const zeleno::GF g(a);
    if (!ph.spectrum.poles().empty() ||
        std::abs(zeleno::bubble(g,g,1/t)-ph.static_weight/t) > 1e-12) return 1;
    std::cout << std::setprecision(16) << t << ' ' << ph.static_weight.real()
              << ' ' << pp.spectrum.moment(0).real() << ' ' << sigma.moment(0).real();
    for (auto p : mixed.poles()) std::cout << ' ' << p.weight.real();
    std::cout << '\n';
  }
}
