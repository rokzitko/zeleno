#include <zeleno/zeleno.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto rows = zeleno::read_table<double,double,int>("input.dat");
  if (rows.size() != 1) return 1;
  const auto [u,beta,count] = rows[0];
  zeleno::Spectrum s({}, {}, {{-u/2, 0.5}, {u/2, 0.5}});
  const zeleno::GF G(s);
  const zeleno::GF Sigma = zeleno::GF::frequency()-G.inverse();
  const auto lines = Sigma.decompose();
  const auto &pole = lines.spectrum().poles().at(0);
  if (pole.energy != 0. || std::abs(pole.weight-u*u/4) > 1e-14) return 1;
  std::cout << "# self-energy residue " << pole.weight.real() << '\n';
  std::vector<double> omega;
  std::vector<zeleno::Complex> positive;
  for (auto iw : zeleno::matsubara_grid(count,beta)) {
    omega.push_back(iw.imag());
    positive.push_back(s(iw));
  }
  const auto g = zeleno::matsubara_values(omega,positive,beta,zeleno::Statistics::fermion,
                                         zeleno::MatsubaraLayout::positive_conjugate);
  std::cout << std::setprecision(16) << g[count].imag() << ' ' << s.imaginary_time(beta/2,beta).real()
            << ' ' << zeleno::iw_to_tau(g,beta,0,1).real() << '\n';
}
