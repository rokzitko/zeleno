#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>
#include <sstream>

int main() {
  const zeleno::RealFrequencyGF bare = std::get<zeleno::RealFrequencyGF>(zeleno::read_gf("input.dat"));
  const auto &w = bare.omega();
  std::vector<zeleno::Complex> sig, free, pole;
  for (auto v : bare.values()) sig.push_back(.25*v);
  const zeleno::RealFrequencyGF sigma(w,sig,bare.statistics(),bare.eta());
  const zeleno::RealFrequencyGF g = bare.dyson(sigma);
  const auto extracted = bare.self_energy(g);
  const auto direct = bare.inverse()-g.inverse();
  const auto a = g.spectral_density();
  std::cout << "# mass inside window " << a.moment(0).real() << '\n';

  std::vector<double> omega, tau;
  for (auto iw : zeleno::matsubara_grid(64,8.,zeleno::Statistics::fermion,true)) {
    omega.push_back(iw.imag());
    free.push_back(1./iw);
    pole.push_back(.25/iw);
  }
  const zeleno::Conventions c({{"unit","eV"},{"spin","per_spin"},{"hartree","absorbed"}});
  auto tagged = [&](const auto &v) {
    return zeleno::MatsubaraGF(omega,v,8.,zeleno::Statistics::fermion,
                               zeleno::MatsubaraLayout::full,1e-10,c);
  };
  const zeleno::MatsubaraGF g0 = tagged(free);
  const zeleno::MatsubaraGF gi = g0.dyson(tagged(pole));
  const auto check = g0.self_energy(gi);
  const auto weiss = (gi.inverse()+check).inverse();
  for (int j = 0; j <= 512; ++j) tau.push_back(j/64.);
  const zeleno::ImaginaryTimeGF gt = gi.to_tau(tau,std::vector<zeleno::Complex>{1.,0.,.25,0.});
  std::ostringstream text;
  zeleno::write_gf(text,gt);
  const auto back = gt.to_iw(64);
  c.require_compatible(back.conventions());
  for (size_t j = 0; j < omega.size(); ++j)
    if (std::abs(back.values()[j]-gi.values()[j]) > 6e-6 ||
        std::abs(check.values()[j]-pole[j]) > 1e-13 ||
        std::abs(weiss.values()[j]-free[j]) > 1e-13) return 1;
  std::cout << "# occupation " << -gt.values().back().real() << '\n';
  for (size_t j = 0; j < w.size(); ++j) {
    if (std::abs(extracted.values()[j]-sig[j]) > 1e-13 ||
        std::abs(direct.values()[j]-sig[j]) > 1e-13) return 1;
    std::cout << std::setprecision(16) << w[j] << ' ' << a.density()[j].real() << ' '
              << g.values()[j].real() << ' ' << g.values()[j].imag() << '\n';
  }
}
