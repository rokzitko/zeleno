#include <zeleno/matrix_spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  for (const auto &[j,v] : zeleno::read_table<double,double>("input.dat")) {
    Matrix h = Matrix::Zero(3,3);
    h(0,1) = {0,j};
    h(1,0) = {0,-j};
    h(0,2) = h(2,0) = v;
    Eigen::SelfAdjointEigenSolver<Matrix> eig(h);
    std::vector<zeleno::MatrixPole> lines;
    for (int k = 0; k < 3; ++k) {
      const auto u = eig.eigenvectors().col(k).head(2);
      lines.push_back({eig.eigenvalues()[k],u*u.adjoint()});
    }
    const zeleno::MatrixSpectrum local({}, {}, lines);
    const auto poles = zeleno::matrix_bath_poles(local);
    if (poles.size() != 1) return 1;
    std::cout << std::setprecision(16) << j << ' ' << v << ' ' << lines[1].weight(1,1).real()
              << ' ' << j*j+v*v << ' ' << poles[0].energy << ' ' << poles[0].weight(0,0).real() << '\n';
  }
}
