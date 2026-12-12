#include <zeleno/power_band.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  zeleno::PowerBand edge(0.,1.,-.5);
  std::cout << "# mass, A(1/4), Im G(1/4): " << edge.moment(0).real()
            << ' ' << edge.continuum(.25).real() << ' ' << edge(.25).imag() << '\n';
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  for (double beta, c, omega; input >> beta >> c >> omega;) {
    zeleno::Spectrum boson({}, {}, {{omega,1.},{-omega,-1.}});
    const auto mid = boson.boson_time(beta/2,beta,c);
    const auto n = edge.occupation(1/beta);
    if (std::abs(edge.imaginary_time(beta,beta)+n) > 1e-11) return 1;
    std::cout << std::setprecision(16) << beta << ' ' << n.real()
              << ' ' << mid.real() << ' ' << boson(0.).real()-beta*c << '\n';
  }
  return !input.eof();
}
