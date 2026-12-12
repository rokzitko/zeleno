#include <zeleno/matrix_spectrum.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Complex;
  using zeleno::Matrix;
  Matrix p(2,2);
  p << .5,Complex(0,-.5),Complex(0,.5),.5;
  const Matrix q = Matrix::Identity(2,2)-p, zero = Matrix::Zero(2,2);
  const zeleno::MatrixSpectrum f({-1.,1.},{p/4,p/4},{{0.,q}});
  const std::vector<Matrix> c{zero,zero,p/4}, d{zero,zero,zero,p};
  if ((f.continuum(0)-p/4).norm() > 1e-13 || (f.moment(0)-p/2-q).norm() > 1e-13) return 1;
  if ((f.moment_about(2,0.)-p/6).norm() > 1e-13) return 1;
  if ((f({0.,1.})+Complex(0,1)*(zeleno::pi*p/8+q)).norm() > 1e-13) return 1;
  const auto full = zeleno::matrix_completed_transform(f,Complex(0,1),c);
  if ((full.value+Complex(0,1)*(p/2+q)).norm() > 1e-13) return 1;
  const zeleno::MatrixSpectrum b({-1.,0.,1.},{-p,zero,p});
  const std::vector<Complex> off{0.,0.,0.,p(0,1)};
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  for (double beta; input >> beta;) {
    const auto compact = f.occupation(1/beta);
    if ((f.imaginary_time(beta,beta)+compact).norm() > 1e-13) return 1;
    const auto n = zeleno::matrix_completed_occupation(f,1/beta,c);
    const auto gt = zeleno::matrix_completed_imaginary_time(f,beta,beta,c);
    if ((gt+n).norm() > 1e-13) return 1;
    const auto mid = b.boson_time(beta/2,beta);
    const auto total = zeleno::matrix_completed_boson_time(b,beta/2,beta,d);
    const auto check = zeleno::completed_boson_time(b.element(0,1),beta/2,beta,off);
    if (std::abs(check-total(0,1)) > 1e-13) return 1;
    std::cout << std::setprecision(16) << beta << ' ' << compact(0,1).imag()
              << ' ' << n(0,1).imag() << ' ' << n(0,0).real() << ' '
              << mid.trace().real() << ' ' << total.trace().real() << '\n';
  }
  return !input.eof();
}
