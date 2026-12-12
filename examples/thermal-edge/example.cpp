#include <zeleno/power_band.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  zeleno::PowerBand edge(0.,1.,-.5);
  std::cout << "# mass, A(1/4), Im G(1/4): " << edge.moment(0).real()
            << ' ' << edge.continuum(.25).real() << ' ' << edge(.25).imag() << '\n';
  for (const auto &[beta,c,omega] : zeleno::read_table<double,double,double>("input.dat")) {
    zeleno::Spectrum boson({}, {}, {{omega,1.},{-omega,-1.}});
    const auto mid = boson.boson_time(beta/2,beta,c);
    const auto n = edge.occupation(1/beta);
    if (std::abs(edge.imaginary_time(beta,beta)+n) > 1e-11) return 1;
    std::cout << std::setprecision(16) << beta << ' ' << n.real()
              << ' ' << mid.real() << ' ' << boson(0.).real()-beta*c << '\n';
  }
}
