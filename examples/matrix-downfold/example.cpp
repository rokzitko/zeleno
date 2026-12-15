#include <zeleno/matrix_gf.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const zeleno::Complex i(0,1);
  zeleno::Matrix h(2,2), u(2,1);
  h << 0.,i,-i,0.;
  u << 1.,0.;
  const zeleno::MatrixGF den = zeleno::MatrixGF::frequency(2)-h;
  const zeleno::MatrixGF g = den.inverse();
  const auto local = den.schur_complement(std::vector<int>{0}).inverse();
  const auto proj = g.project(u);
  const auto x = zeleno::GF::frequency();
  const auto pair = (x-1.).inverse()*(x+1.).inverse();
  const zeleno::GF d = x*pair;
  for (auto [omega] : zeleno::read_table<double>("input.dat")) {
    const auto w = i*omega, v = i*std::nextafter(omega,omega+1.);
    if ((local(w)-proj(w)).norm() > 1e-14 ||
        std::abs(g.derivative(w)(0,0)-d.divided_difference(w,v)) > 1e-14 ||
        std::abs(g.divided_difference(w,v)(0,0)-d.derivative(w)) > 1e-14 ||
        (g.adjoint()(w)-g(w)).norm() > 1e-14 ||
        (g.reflected()(w)+g.transpose()(w)).norm() > 1e-14 ||
        std::abs(d.adjoint()(w)+d.reflected()(w)) > 1e-14) return 1;
    std::cout << std::setprecision(16) << omega << ' ' << local(w)(0,0).imag()
              << ' ' << d.derivative(w).real() << ' ' << pair(w).real() << '\n';
  }
}
