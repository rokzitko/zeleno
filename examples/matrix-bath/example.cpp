#include <zeleno/matrix.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  using zeleno::Complex;
  Matrix h(2,2), t(2,2);
  h << .25,Complex(.25,.5),Complex(.25,-.5),-.25;
  t << 0.,Complex(0,.5),Complex(0,-.5),.75;
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> omega;
  std::vector<zeleno::MatrixEstimate> direct;
  for (double w; input >> w;) {
    const Matrix a = Complex(0,w)*Matrix::Identity(2,2)-h;
    const Matrix plus = (a-t).inverse(), minus = (a+t).inverse();
    const Matrix g = (plus+minus)/2., odd = (plus-minus)/2.;
    const auto d = zeleno::matrix_lattice_hybridization(g,t*odd,odd*t,t*g*t).value;
    std::cout << std::setprecision(16) << w << ' ' << w*d(0,1).real() << ' '
              << w*d(0,1).imag() << ' ' << -w*d.trace().imag() << '\n';
    omega.push_back(w);
    direct.push_back(zeleno::matrix_hybridization(a,g));
  }
  if (!input.eof() || omega.empty()) return 1;
  for (const auto &f : zeleno::diagnose_conditioning(omega,direct,1e-8,1e-13,1e6))
    std::cout << "# " << f.test << " at " << *f.frequency << ": " << f.note << '\n';
}
