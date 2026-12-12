#include <zeleno/matrix.hpp>
#include <zeleno/table.hpp>
#include <iostream>

int main() {
  zeleno::Matrix g(2,2);
  const auto rows = zeleno::read_table<double,double,double,double>("input.dat");
  if (rows.size() != 2) return 1;
  for (int i = 0; i < 2; ++i) {
    const auto [a,b,c,d] = rows[i];
    g(i,0) = {a,b};
    g(i,1) = {c,d};
  }
  const auto p = zeleno::project_damping(g);
  const Eigen::SelfAdjointEigenSolver<zeleno::Matrix> eig(zeleno::damping(p.value));
  std::cout << p.minimum_eigenvalue << ' ' << p.correction_norm << ' '
            << eig.eigenvalues().transpose() << '\n';
}
