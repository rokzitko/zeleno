#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  zeleno::OperatorTable d(4,std::vector<zeleno::Complex>(4));
  d[0][1] = d[2][3] = 1.;
  for (auto [u,beta] : zeleno::read_table<double,double>("input.dat")) {
    const std::vector<double> levels{0.,-u/2,-u/2,0.};
    const zeleno::Spectrum s = zeleno::lehmann(levels,d,beta).spectrum;
    const zeleno::GF g(s);
    const auto sigma = u/2+(u*u/4)/zeleno::GF::frequency();
    const auto n = zeleno::matsubara_sum(g,beta);
    const auto D = zeleno::matsubara_sum_product(g,sigma,beta)/u;
    const double expected = .5/(1+std::exp(beta*u/2));
    const zeleno::ImpurityParameters p{u,-u/2,beta,.5,expected,1e-8,true,{"Half filling"}};
    for (auto f : zeleno::audit_impurity(g,sigma,zeleno::GF(0.),p))
      if (f.status == zeleno::Status::fail) return 1;
    const auto [occ,empty] = s.thermal_split(1/beta);
    const auto pairs = zeleno::convolve(occ.reflected(),empty);
    const auto energy = s.reweight([=](double e) { return e+u/2; });
    if (std::abs(energy.occupation(1/beta)-u*D) > 1e-14) return 1;
    std::cout << std::setprecision(16) << beta << ' ' << n.real() << ' ' << D.real()
              << ' ' << zeleno::bubble(g,g,beta).real() << ' '
              << pairs.pole_weight(u/2,2*u).real() << '\n';
  }
}
