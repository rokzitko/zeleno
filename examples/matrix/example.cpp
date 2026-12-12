#include <zeleno/matrix.hpp>
#include <fstream>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  zeleno::Matrix g(2,2);
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) {
      double re, im;
      if (!(input >> re >> im)) return 1;
      g(i,j) = {re,im};
    }
  const auto p = zeleno::project_damping(g);
  const Eigen::SelfAdjointEigenSolver<zeleno::Matrix> eig(zeleno::damping(p.value));
  std::cout << p.minimum_eigenvalue << ' ' << p.correction_norm << ' '
            << eig.eigenvalues().transpose() << '\n';
}
