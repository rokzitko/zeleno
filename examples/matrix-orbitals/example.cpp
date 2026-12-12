#include <zeleno/matrix.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto rows = zeleno::read_table<double,double,double,double>("input.dat");
  if (rows.size() != 1) return 1;
  const auto [e0,e1,v,eta] = rows[0];
  using zeleno::Matrix;
  Matrix hop(2,2);
  hop << 0.,zeleno::Complex(0,v),zeleno::Complex(0,-v),0.;
  for (int j = -128; j <= 128; ++j) {
    const zeleno::Complex q(j/128.,eta);
    Matrix g0 = Matrix::Zero(2,2);
    g0(0,0) = 1./(q-e0);
    g0(1,1) = 1./(q-e1);
    const auto g = zeleno::matrix_dyson(g0,hop).value;
    const Matrix a = zeleno::damping(g)/zeleno::pi;
    if (a.selfadjointView<Eigen::Lower>().eigenvalues().minCoeff() < -1e-13) return 1;
    std::cout << std::setprecision(16) << q.real() << ' ' << a(0,0).real() << ' '
              << a(1,1).real() << ' ' << a(0,1).imag() << '\n';
  }
}
