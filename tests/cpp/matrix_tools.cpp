// SPDX-License-Identifier: GPL-3.0-or-later
#include <doctest/doctest.h>
#include <zeleno/matrix_chain.hpp>
#include <zeleno/matrix_causality.hpp>
#include <zeleno/matrix_diagrams.hpp>

using namespace zeleno;

TEST_CASE("Joint positivity sees a change of orbital phase between measurements") {
  Matrix a(2,2);
  a << 1., Complex(0,1), Complex(0,-1), 1.;
  const std::vector<Complex> z{{0.,1.}};
  const std::vector<Matrix> g{-Complex(0,1)*a};
  CHECK(matrix_check_joint(z,g,std::vector<Matrix>{a}).back().status == Status::pass);
  CHECK(matrix_check_joint(z,g,std::vector<Matrix>{a.transpose()}).back().status == Status::fail);
  Matrix swap(2,2);
  swap << 0.,1.,1.,0.;
  CHECK(matrix_check_symmetry(std::vector{1.},g,swap).status == Status::fail);
  CHECK_THROWS(matrix_check_symmetry(std::vector{1.},g,a));
}

TEST_CASE("Noncommuting bath moments and a deflating block chain") {
  Matrix a(2,2), b(2,2);
  a << 1., Complex(0,1), Complex(0,-1), 1.;
  b << 1., 1., 1., 1.;
  const MatrixSpectrum bath({-1.,1.},{a,b},{{2.,a}});
  const auto s = matrix_discretize(bath,std::vector<double>{-1.,1.});
  CHECK((s.moment(0)-a*2.-b).norm() < 1e-13);
  CHECK((s.moment(1)-2.*a-(b-a)/3.).norm() < 1e-13);
  const auto c = matrix_to_chain(s);
  REQUIRE(c.onsite().size() == 2);
  CHECK(c.onsite().back().rows() == 1);
  const Complex z(.2,.3);
  CHECK((c(z)-s(z)).norm() < 1e-12);
  CHECK((c.spectrum()(z)-s(z)).norm() < 1e-12);
  const MatrixGF g(s);
  CHECK(((g*MatrixGF(a)).derivative(z)-g.derivative(z)*a).norm() < 1e-12);
  CHECK((g.adjoint()(z)-g(std::conj(z)).adjoint()).norm() < 1e-12);
  CHECK(matrix_check_causality(std::vector<Complex>{z},std::vector<Matrix>{s(z)}).status == Status::pass);
}

TEST_CASE("Complex vertex and a singular tail of a matrix continued fraction") {
  const Matrix unit = Matrix::Identity(2,2), zero = Matrix::Zero(2,2);
  const BlockChain chain(unit,{zero,zero},{unit});
  CHECK(chain(0.).isZero());
  Matrix p(2,2), v(1,4);
  const Complex i(0.,1.);
  p << 1.,-i,i,1.;
  v << 1.,0.,i,0.;
  const MatrixSpectrum a({}, {}, {{-1.,p}}), b({}, {}, {{1.,unit}});
  CHECK(matrix_particle_hole(a,b,v,0.).spectrum.moment(0)(0,0) == 4.);
  const MatrixGF g(a);
  CHECK((g.project(unit)(i)-g(i)).norm() < 1e-14);
  CHECK_THROWS(g.schur_complement(std::vector<int>{1,1}));
}

TEST_CASE("Deep logarithmic bath retains the innermost matrix shell") {
  Matrix a(2,2), b(2,2);
  a << .4, Complex(0,.15), Complex(0,-.15), .6;
  b << .55, .12, .12, .45;
  // A large Lambda probes 208 binary orders with a small Hamiltonian.
  const auto s = matrix_discretize(MatrixSpectrum({-1.,1.},{a,b}),logarithmic_grid(1.,256.,26));
  const auto chain = matrix_to_chain(s);
  const Complex z(0.,0x1p-209);
  const Matrix ref = s(z);
  CHECK((chain(z)-ref).norm() < 2e-12*ref.norm());
  CHECK((chain.spectrum()(z)-ref).norm() < 2e-12*ref.norm());
}
