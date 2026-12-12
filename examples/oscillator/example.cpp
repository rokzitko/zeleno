#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto rows = zeleno::read_table<double,double,double>("input.dat");
  if (rows.size() != 1) return 1;
  const auto [e,beta,c] = rows[0];
  const auto s = zeleno::Spectrum::from_poles({{-e,-1.},{e,1.}});
  const auto b = zeleno::Statistics::boson;
  std::vector<double> t;
  for (int j = 0; j <= 512; ++j) t.push_back(beta*j/512);
  const auto d = s.boson_time(t,beta,c);
  auto g = s(zeleno::matsubara_grid(64,beta,b,true));
  g[64] -= beta*c;
  const auto back = zeleno::tau_to_iw(t,d,std::vector{0,1,2},b);
  for (int j = 0; j < 3; ++j)
    if (std::abs(back[j]-g[64+j]) > 1.1e-5) return 1;
  const std::vector<zeleno::Complex> moments{0.,2*e,0.,2*e*e*e};
  const auto restored = zeleno::iw_to_tau_moments(g,beta,t,moments,b);
  std::cout << "# zero mode " << g[64].real() << '\n';
  for (size_t j = 0; j < t.size(); ++j) {
    if (std::abs(restored[j]-d[j]) > 2e-10) return 1;
    std::cout << std::setprecision(16) << t[j] << ' ' << s.boson_time(t[j],beta).real()
              << ' ' << d[j].real() << '\n';
  }
}
