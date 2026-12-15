#include <zeleno/matrix_gf.hpp>
#include <zeleno/matrix_lehmann.hpp>
#include <iomanip>
#include <iostream>

int main() {
  zeleno::Matrix d = zeleno::Matrix::Zero(4,4), f = d;
  d(0,1) = d(2,3) = f(0,2) = 1.;
  f(1,3) = -1.;
  const std::vector<zeleno::Matrix> ops{
      (d+f)/std::sqrt(2.),zeleno::Complex(0,1)*(d-f)/std::sqrt(2.)};
  for (auto [a,b,beta] : zeleno::read_table<double,double,double>("input.dat")) {
    const std::vector<double> levels{0.,a,b,a+b};
    const zeleno::MatrixSpectrum s = zeleno::matrix_lehmann(levels,ops,beta).spectrum;
    const auto n = s.integrate([=](double e) { return zeleno::fermi(e,1/beta); });
    const zeleno::MatrixGF inverse = zeleno::MatrixGF(s).inverse();
    const auto inv = inverse.decompose_adaptive();
    if ((inv.constant()+s.moment(1)).norm() > 1e-14) return 1;
    std::cout << std::setprecision(16) << beta << ' ' << -inv.constant()(0,1).imag()
              << ' ' << n(0,0).real() << ' ' << n(0,1).imag() << '\n';
  }
}
