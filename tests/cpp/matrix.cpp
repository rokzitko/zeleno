// SPDX-License-Identifier: GPL-3.0-or-later
#include <doctest/doctest.h>
#include <zeleno/matrix.hpp>

using namespace zeleno;

TEST_CASE("Negative damping direction is invisible on the diagonal") {
  Matrix f(2,2);
  f << Complex(0,-1),2.,-2.,Complex(0,-1);
  auto p = project_damping(f);
  CHECK(std::abs(p.minimum_eigenvalue+1) < 1e-14);
  CHECK(std::abs(p.correction_norm-1) < 1e-14);
  CHECK(project_damping(p.value).minimum_eigenvalue > -1e-14);
  CHECK((nambu_rotate(p.value,0.72)-project_damping(nambu_rotate(f,0.72)).value).norm() < 1e-14);
  CHECK_THROWS(project_damping(Matrix{}));
}

TEST_CASE("Noncommuting matrix Dyson and singularity") {
  Matrix g0(2,2), sigma(2,2);
  g0 << Complex(1,-1), 0.2, 0.2, Complex(0,-2);
  sigma << 0., Complex(0,1), Complex(0,-1), -0.5;
  const auto result = matrix_dyson(g0,sigma);
  CHECK((result.value-(g0.inverse()-sigma).inverse()).norm() < 1e-14);
  CHECK(result.relative_residual < 1e-14);
  CHECK_THROWS(matrix_dyson(Matrix::Identity(2,2),Matrix::Identity(2,2)));
}

TEST_CASE("Recover high-frequency moments with a static Hartree shift") {
  std::vector<Complex> z, f;
  for (int j = 10; j < 80; ++j) {
    const Complex v(0,j);
    z.push_back(v);
    f.push_back(2.+1./v+Complex(1.,0.4)/(v*v));
  }
  auto fit = fit_tail(z,f,2,2.);
  CHECK(std::abs(fit.moments[0]-1.) < 1e-13);
  CHECK(std::abs(fit.moments[1]-Complex(1.,0.4)) < 1e-12);
  CHECK_THROWS(fit_tail(f,std::vector<Complex>{1.},2));
  CHECK_THROWS(fit_tail(std::vector<Complex>{1.,1.},std::vector<Complex>{1.,2.},2));
}
