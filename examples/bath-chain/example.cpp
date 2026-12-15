#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  for (auto [d,lambda,n] : zeleno::read_table<double,double,int>("input.dat")) {
    const zeleno::Spectrum bath({-d,d},{.5/d,.5/d});
    const auto edges = zeleno::logarithmic_grid(d,lambda,n);
    const zeleno::Spectrum star = zeleno::discretize(bath,edges);
    const zeleno::JacobiChain chain = zeleno::to_chain(star);
    const auto short_chain = chain.truncated(2);
    const auto gauss = zeleno::gauss_quadrature(bath,2);
    if (zeleno::moment_distance(bath,gauss,4) > 1e-14) return 1;
    const auto coarse = star.compress_poles(d/2);
    if (zeleno::moment_distance(star,coarse,2) > 1e-14) return 1;
    const zeleno::Complex i(0,1);
    if (std::abs(chain.spectrum()(i)-star(i)) > 1e-14) return 1;
    std::cout << std::setprecision(16) << n << ' ' << zeleno::wasserstein_distance(star,bath)
              << ' ' << chain(i).imag() << ' ' << short_chain(i).imag()
              << ' ' << gauss(i).imag() << '\n';
  }
}
