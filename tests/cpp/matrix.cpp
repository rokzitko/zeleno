// SPDX-License-Identifier: GPL-3.0-or-later
#include <doctest/doctest.h>
#include <zeleno/matrix_reconstruction.hpp>
#include <zeleno/matrix_gf.hpp>
#include <zeleno/spectrum_io.hpp>

using namespace zeleno;

TEST_CASE("Inverse of a projected resolvent retains the original orbital metric") {
  Matrix c(2,2);
  c << 2.,Complex(0,.5),0.,1.;
  Matrix a = Matrix::Zero(2,2), b = a;
  a(0,0) = .75;
  b(0,0) = .25;
  b(1,1) = 1.;
  const MatrixGF g(MatrixSpectrum({}, {},{{-1.,c*a*c.adjoint()},{1.,c*b*c.adjoint()}}));
  const Matrix inv = c.inverse();
  const auto raw = g.inverse();
  const auto d = raw.decompose();
  REQUIRE(d.spectrum().poles().size() == 1);
  CHECK((d.linear()-inv.adjoint()*inv).norm() < 1e-14);
  for (auto z : {Complex(.1,.25),Complex(0.,-3.)}) {
    Matrix ref = Matrix::Zero(2,2);
    ref(0,0) = z+.5-.75/(z-.5);
    ref(1,1) = z-1.;
    const Matrix expected = inv.adjoint()*ref*inv;
    CHECK((raw(z)-expected).norm() < 1e-14);
    CHECK((d(z)-expected).norm() < 1e-14);
  }
  CHECK_THROWS_AS(g+MatrixGF::frequency(3),std::invalid_argument);
  CHECK_THROWS_AS(MatrixGF::frequency(2).inverse()(0.),std::domain_error);
}

TEST_CASE("The Nambu partner reflects a logarithmic edge and its spectral projector") {
  const Matrix unit = Matrix::Identity(2,2);
  Matrix a = Matrix::Zero(2,2);
  a(0,0) = .5;
  const auto plus = MatrixSpectrum::from_bands({{{0,1},{a,a},0.,0.,{},2}});
  const auto s = plus+plus.particle_hole();
  CHECK((s.moment(0)-unit).norm() < 1e-14);
  CHECK(std::abs(s.moment(1)(1,1)+.125) < 1e-14);
  CHECK(std::abs(s.continuum(-.5)(1,1)-.5*std::pow(std::log(2.),2)) < 1e-14);
  CHECK(s.element(0,0).continuum(-.5) == 0.);
}

TEST_CASE("Matrix Dyson residues include a degenerate crossing inside the continuum gap") {
  const Matrix unit = Matrix::Identity(2,2);
  const auto plus = MatrixSpectrum::from_bands({{{1,2},{unit,unit},-.5}});
  const auto s = plus+plus.particle_hole();
  std::stringstream file;
  write_spectrum(file,s);
  const auto copy = read_spectrum<MatrixSpectrum>(file);
  const auto states = matrix_bound_states(0.*unit,copy,-1.,1.);
  REQUIRE(states.size() == 1);
  CHECK(states[0].energy == 0.);
  // 2 integral_1^2 dE / (sqrt(E-1) E^2) = 1+pi/2.
  CHECK((states[0].weight-unit/(2+pi/2)).norm() < 1e-13);
  CHECK((copy.only_poles().moment(0)).isZero(0.));
}

TEST_CASE("Nambu particle and hole poles are paired across zero") {
  const Matrix unit = Matrix::Identity(2,2);
  Matrix a = unit;
  a(0,0) = -.2;
  MatrixSpectrum s({}, {}, {{-1.,a},{1.,unit-a}});
  const auto fit = reconstruct_matrix_spectrum(s,std::vector<Matrix>{unit},{},true);
  CHECK((fit.spectrum.moment(0)-unit).norm() < 1e-11);
  CHECK(std::abs(fit.spectrum.poles()[0].weight(0,0)) < 1e-12);
  CHECK(std::abs(fit.spectrum.poles()[1].weight(1,1)) < 1e-12);
}

TEST_CASE("Only one orbital retains a bath pole at a degenerate zero") {
  const Matrix unit = Matrix::Identity(2,2);
  Matrix s = unit;
  s(0,0) = 0.;
  const auto rows = separate_matrix_bath_poles(std::vector<MatrixPole>{{0.,unit}},
                                               std::vector<MatrixPole>{{0.,s}});
  REQUIRE(rows.size() == 1);
  REQUIRE(rows[0].bath.has_value());
  CHECK((rows[0].bath->weight+s-unit).norm() < 1e-15);
}

TEST_CASE("Two ordered eigenvalues can cross in one gap without a determinant sign change") {
  const Matrix unit = Matrix::Identity(2,2);
  Matrix a(2,2);
  a << 0.5, Complex(0,0.25), Complex(0,-0.25), 0.5;
  const MatrixSpectrum s({}, {}, {{-1.,a},{1.,unit-a}});
  CHECK(s.dimension() == 2);
  CHECK((s.moment(0)-unit).norm() == 0.);
  CHECK(s.element(0,1).moment(1) == Complex(0,-0.5));
  CHECK_THROWS(s.element(2,0));
  const auto poles = matrix_bath_poles(s);
  REQUIRE(poles.size() == 2);
  CHECK(std::abs(poles[0].energy+0.5) < 1e-15);
  CHECK(std::abs(poles[1].energy-0.5) < 1e-15);
  CHECK((poles[0].weight+poles[1].weight-0.75*unit).norm() < 2e-15);
  CHECK((poles[1].weight-1.5*(a-0.25*unit)).norm() < 2e-15);
  CHECK(matrix_bath_poles(s,std::pair{-0.4,0.4}).empty());
  CHECK_THROWS(matrix_bath_poles(s,std::pair{-2.,0.}));
  CHECK_THROWS(MatrixSpectrum({}, {}, {{-1.,a},{1.,Matrix::Identity(3,3)}}));
}

TEST_CASE("A degenerate zero in a continuum gap has one full-rank residue") {
  const Matrix unit = Matrix::Identity(2,2), zero = Matrix::Zero(2,2);
  const MatrixSpectrum s({-2.,-1.,1.,2.},{unit,zero,zero,unit});
  const auto poles = matrix_bath_poles(s);
  REQUIRE(poles.size() == 1);
  CHECK(poles[0].energy == 0.);
  CHECK((poles[0].weight-unit/(2*std::log(2.)-1)).norm() < 4e-15);
  CHECK_THROWS(matrix_bath_poles(s,std::pair{-1.1,1.}));
  CHECK_THROWS(matrix_bath_poles(MatrixSpectrum({}, {}, {{-1.,-unit},{1.,2*unit}})));
}

TEST_CASE("A local pole and a bath pole at the same energy") {
  // Two orbitals with hopping 0.3i and one bath orbital coupled by 0.4.
  // All three site energies are equal. Split the middle spectral line.
  Matrix a(2,2), center = Matrix::Zero(2,2), residue = Matrix::Zero(2,2);
  a << 0.5, Complex(0,0.3), Complex(0,-0.3), 0.18;
  center(1,1) = 0.64;
  residue(0,0) = 0.16;
  const double e = 1e8;
  const MatrixSpectrum s({}, {}, {{e+0.5,a},{e,0.25*center},{e-0.5,a.conjugate()},{e,0.75*center}});
  const auto poles = matrix_bath_poles(s);
  REQUIRE(poles.size() == 1);
  CHECK(poles[0].energy == e);
  CHECK((poles[0].weight-residue).norm() < 5e-16);
  CHECK(matrix_bath_poles(s,std::pair{e-0.5,e}).empty());
  CHECK(matrix_bath_poles(s,std::pair{e,e+0.5}).empty());
}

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
  const auto reconstructed = matrix_self_energy(g0,result.value);
  CHECK((reconstructed.value-sigma).norm() < 1e-14);
  CHECK(reconstructed.relative_residual < 1e-14);
  CHECK(std::isinf(matrix_self_energy(g0,g0).cancellation));
  CHECK_THROWS(matrix_dyson(Matrix::Identity(2,2),Matrix::Identity(2,2)));
}

TEST_CASE("The ordered matrix estimator solves G X = right") {
  Matrix g(2,2), x(2,2), left(2,2);
  g << 1., Complex(1.,-1.), 0., 2.;
  x << Complex(0,1), 0.5, -1., 1.;
  left << 1., 2., Complex(0,1), 0.;
  const Matrix unit = Matrix::Identity(2,2);
  const Matrix right = g*x, composite = left*x;
  const auto result = matrix_improved_self_energy(unit,g,left,right,composite);
  CHECK((result.value-unit).norm() < 1e-15);
  CHECK(result.relative_residual < 1e-15);
  CHECK_THROWS(matrix_improved_self_energy(unit,g,left,right,Matrix::Zero(3,3)));
  CHECK_THROWS(matrix_improved_self_energy(unit,Matrix::Zero(2,2),left,right,composite));
  CHECK_THROWS(matrix_lattice_hybridization(g,left,Matrix::Constant(2,2,NAN),composite));
  CHECK_THROWS(matrix_self_energy(Matrix::Zero(2,2),g));
  CHECK_THROWS(matrix_hybridization(g,Matrix::Zero(2,2)));
  const auto large = matrix_improved_self_energy(unit,unit,1e10*unit,1e10*unit,1e20*unit);
  CHECK(large.value == unit);
  CHECK(large.cancellation > 1e20);
}

TEST_CASE("Condition and cancellation can be worst at different frequencies") {
  const Matrix unit = Matrix::Identity(2,2);
  Matrix g = unit;
  g(1,1) = 1e-10;
  const std::vector results{matrix_hybridization(unit,g),matrix_hybridization(unit,unit)};
  const auto report = diagnose_conditioning(std::vector{-3.,2.},results,1e-8,1e-12,1e5);
  REQUIRE(report.size() == 3);
  CHECK(report[0].status == Status::inconclusive);
  CHECK(report[0].frequency == -3.);
  CHECK(report[0].note.find("5.65 decimal digits") != std::string::npos);
  CHECK(report[1].status == Status::pass);
  CHECK(report[2].status == Status::inconclusive);
  CHECK(report[2].frequency == 2.);
  CHECK_FALSE(report[2].value.has_value());
  CHECK(report[2].note.find("0 decimal digits") != std::string::npos);
  CHECK_THROWS(diagnose_conditioning(std::vector{0.},results,1e-8,1e-12,1e5));
}

TEST_CASE("The sampled bath solves G Delta = G zeta - I in orbital order") {
  const double d = 0x1p-28;
  Matrix g(2,2), zeta(2,2);
  g << 1-d, Complex(0,(1-d)/2), 0., 2.;
  zeta << 1+d, Complex(0,-.25), 0., .5;
  const auto bath = matrix_hybridization(zeta,g);
  Matrix expected = Matrix::Zero(2,2);
  expected(0,0) = -d*d/(1-d);
  CHECK((bath.value-expected).norm() < 1e-15*expected.norm());
  g(0,0) = zeta(0,0) = 1.;
  g(0,1) = Complex(0,.5);
  const auto zero = matrix_hybridization(zeta,g);
  CHECK(zero.value.isZero(0.));
  CHECK(std::isinf(zero.cancellation));
  CHECK(zero.relative_residual == 0.);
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
