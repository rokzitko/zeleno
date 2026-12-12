#include <zeleno/matrix.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  using zeleno::Complex;
  Matrix h(2,2), v(2,1), system(3,3);
  h << .2,.3,.3,-.2;
  v << .4,Complex(0,.3);
  system << h,v,v.adjoint(),0.;
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<Complex> freq, off;
  std::vector<double> omega;
  std::vector<zeleno::MatrixDysonResult> solves;
  for (double w; input >> w;) {
    const Complex z(0,w);
    const Matrix g0 = (z*Matrix::Identity(2,2)-h).inverse();
    const Matrix full = (z*Matrix::Identity(3,3)-system).inverse();
    const Matrix g = full.topLeftCorner(2,2);
    const auto estimate = zeleno::matrix_improved_self_energy(
      Matrix::Zero(2,2),g,v*full.bottomLeftCorner(1,2),
      full.topRightCorner(2,1)*v.adjoint(),v*full(2,2)*v.adjoint());
    const Matrix sigma = zeleno::matrix_self_energy(g0,g).value;
    if ((estimate.value-sigma).norm() > 1e-13) return 1;
    solves.push_back(zeleno::matrix_dyson(g0,sigma));
    if ((solves.back().value-g).norm() > 1e-13) return 1;
    omega.push_back(w);
    freq.push_back(z);
    off.push_back(estimate.value(0,1));
    std::cout << std::setprecision(16) << w << ' ' << g(0,0).real() << ' '
              << g(0,0).imag() << ' ' << sigma(0,1).real() << '\n';
  }
  if (!input.eof() || freq.empty()) return 1;
  for (const auto &f : zeleno::diagnose_conditioning(omega,solves,1e-8,1e-13))
    if (f.status != zeleno::Status::pass) return 1;
  const auto tail = zeleno::fit_tail(freq,off,1);
  std::cout << "# off-diagonal pole weight: " << tail.moments[0] << '\n';
  return std::abs(tail.moments[0]-Complex(0,-.12)) > 1e-13;
}
