#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> w, tau;
  std::vector<zeleno::Complex> data;
  for (auto [x,r,i] : zeleno::read_table<double,double,double>("input.dat")) {
    w.push_back(x);
    data.emplace_back(r,i);
  }
  const auto g = zeleno::matsubara_values(w,data,8.,zeleno::Statistics::fermion,
                                         zeleno::MatsubaraLayout::positive_conjugate);
  for (int j = 0; j <= 256; ++j) tau.push_back(j/32.);
  const auto gt = zeleno::iw_to_tau(g,8.,tau,1.,.5);
  const auto raw = zeleno::iw_to_tau(g,8.,tau);
  const auto back = zeleno::tau_to_iw(tau,gt,std::vector{0,1,2,3,4,5,6,7});
  if (data.size() < back.size()) return 1;
  double error = 0;
  for (size_t j = 0; j < back.size(); ++j)
    error = std::max(error,std::abs(back[j]-data[j]));
  std::cout << "# maximum return error " << error << '\n';
  if (error > 5e-5) return 1;
  for (size_t j = 0; j < tau.size(); ++j)
    std::cout << std::setprecision(16) << tau[j] << ' ' << gt[j].real() << ' '
              << raw[j].real() << ' ' << gt[j].real()+std::exp(-tau[j]/2)/(1+std::exp(-4.)) << '\n';
}
