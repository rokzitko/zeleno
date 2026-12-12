#include <zeleno/matrix_spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  using zeleno::Complex;
  Matrix h = Matrix::Zero(6,6);
  h.topLeftCorner(2,2) << -.31,Complex(.1,.17),Complex(.1,-.17),.4;
  const auto rows = zeleno::read_table<double,double,double,double,double>("input.dat");
  if (rows.size() != 4) return 1;
  for (int j = 2; j < 6; ++j) {
    const auto [e,a,b,c,d] = rows[j-2];
    h(j,j) = e;
    h(0,j) = {a,b};
    h(1,j) = {c,d};
  }
  h.bottomLeftCorner(4,2) = h.topRightCorner(2,4).adjoint();
  Eigen::SelfAdjointEigenSolver<Matrix> eig(h);
  std::vector<zeleno::MatrixPole> lines;
  for (int j = 0; j < 6; ++j) {
    const auto u = eig.eigenvectors().col(j).head(2);
    lines.push_back({eig.eigenvalues()[j],u*u.adjoint()});
  }
  const zeleno::MatrixSpectrum local({}, {}, lines);
  const auto inverse = zeleno::matrix_bath_poles(local);
  for (const auto &[e,r] : inverse) {
    const auto rank = (r.selfadjointView<Eigen::Lower>().eigenvalues().array() > 1e-12).count();
    std::cout << std::setprecision(16) << e << ' ' << rank << ' ' << r(0,0).real()
              << ' ' << r(0,1).imag() << ' ' << r(1,1).real() << '\n';
  }
  const auto v = h.col(3).head(2);
  const std::vector<zeleno::MatrixPole> sigma{{h(3,3).real(),v*v.adjoint()}};
  const auto parts = zeleno::separate_matrix_bath_poles(inverse,sigma,1e-12);
  if (parts.size() != 3 || !parts[1].bath) return 1;
  std::cout << "# remaining trace at 0.17: " << parts[1].bath->weight.trace().real() << '\n';
}
