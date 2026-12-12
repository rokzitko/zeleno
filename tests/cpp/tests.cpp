// SPDX-License-Identifier: GPL-3.0-or-later
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>
#include <zeleno/zeleno.hpp>

using namespace zeleno;

TEST_CASE("Delete a whole correlated bin before forming the nonlinear estimate") {
  std::vector<std::vector<Complex>> bins{{1e16,2e16},{1.,2.},{2.,4.},{3.,6.}};
  const auto ratio = [](const auto &m) { return std::vector<Complex>{m[0],m[1]/m[0]}; };
  auto r = jackknife(ratio,bins);
  CHECK(r.replicas[0][0] == 2.);
  CHECK(r.value[1] == 2.);
  CHECK(r.error[1] == 0.);
  bins = {{1.,1.},{3.,9.}};
  r = jackknife(ratio,bins);
  CHECK(r.value[1] == 2.5);
  CHECK(r.error[1] == doctest::Approx(1.));
  bins.back().pop_back();
  CHECK_THROWS(jackknife(ratio,bins));
  const auto p = bin_poles(std::vector<Pole>{{.25,1.}},std::vector{0.,1.});
  REQUIRE(p.size() == 2);
  CHECK(p.front().weight == .75);
  CHECK(p.back().weight == .25);
}

TEST_CASE("A matched inverse-square exterior has a finite value at the join") {
  const Spectrum s({-1.,1.},{1.,1.});
  const std::vector<Complex> c{0.,0.,1.};
  const auto r = completed_transform(s,1.,c);
  CHECK_FALSE(r.exterior);
  CHECK(std::abs(r.value-Complex(2.,-pi)) < 1e-15);
  CHECK(std::abs(completed_transform(s,0.,c).value-Complex(0.,-pi)) < 1e-15);
}

TEST_CASE("A static self-energy is stable across cubic windows") {
  const std::vector<double> w{-4.,-3.,-2.,-1.,1.,2.,3.,4.};
  const std::vector<Complex> g(w.size(),Complex(0,-1)), f(w.size(),Complex(0,-.5)), c(w.size(),Complex(0,-.25));
  const auto r = compare_self_energy(w,.5,g,f,f,c,1e-6);
  CHECK(r.max_difference == 0.);
  CHECK(r.symmetric.violations == 0);
  CHECK(r.symmetric.clipped == w.size());
  const auto scan = scan_low_energy(w,r.symmetric.raw,std::vector{2.,3.,4.},0.,SlopeFit::cubic);
  REQUIRE(scan.selected.has_value());
  CHECK(scan.selected->z == 1.);
  CHECK(scan.selected->damping == 0.);
}

TEST_CASE("Only the residual inverse weight belongs to the bath") {
  const Spectrum s({}, {}, {{-1.,.5},{1.,.5}});
  const auto inverse = bath_poles(s);
  const auto rows = separate_bath_poles(inverse,std::vector<Pole>{{0.,.75}});
  REQUIRE(rows.size() == 1);
  REQUIRE(rows[0].bath.has_value());
  CHECK(rows[0].bath->weight == .25);
  CHECK(separate_bath_poles(inverse,inverse)[0].status == PoleStatus::cancelled);
}

TEST_CASE("The subtracted endpoint convention omits only the divergent constant") {
  const std::vector<double> x{-1.,0.,2.}, y{2.,3.,5.};
  CHECK_THROWS(kramers_kronig(x,y,x));
  const auto r = kramers_kronig(x,y,x,1.,Interpolation::steffen,KKEndpoint::subtracted);
  CHECK(std::abs(r[0]-1.-3./pi) < 1e-15);
  CHECK(std::abs(r[2]-r[0]) < 1e-15);
  CHECK(std::abs(r[1]-1.-3.*(1+std::log(2.))/pi) < 1e-15);
}

TEST_CASE("A mixed measure has independent continuum and discrete contributions") {
  Spectrum s({-2.,0.,2.},{0.,0.25,0.},{{-1.,0.25},{3.,0.25}});
  CHECK(s.moment(0) == 1.);
  CHECK(s.moment(1) == 0.5);
  CHECK(std::abs(s.moment(2)-17./6) < 1e-14);
  CHECK(std::abs(s.occupation(0)-0.5) < 1e-14);
  CHECK(std::abs(s.imaginary_time(0,30)+s.imaginary_time(30,30)+1.) < 1e-13);
  CHECK_THROWS_AS(s(-1.), std::domain_error);
  CHECK(s(Complex(0,-1)) == std::conj(s(Complex(0,1))));
  CHECK(Spectrum{}(0.) == 0.);
  CHECK_THROWS(Spectrum({0.,0.},{0.,1.}));
  CHECK_THROWS(Spectrum({0.,1.},{0.}));
  CHECK_THROWS(Spectrum({}, {}, {{1.,NAN}}));
}

TEST_CASE("Cauchy transform has the correct rim, principal value, and far field") {
  Spectrum flat({-1.,-1e-12,0.,0.2,1.},{0.5,0.5,0.5,0.5,0.5});
  CHECK(std::abs(flat(0.)-Complex(0,-pi/2)) < 1e-14);
  CHECK(std::abs(flat(0.2)-Complex(0.5*std::log(1.5),-pi/2)) < 1e-14);
  CHECK_THROWS_AS(flat(1.), std::domain_error);
  CHECK(std::abs(flat(1e14)*1e14-1.) < 1e-14);
  Spectrum odd({-1.,1.},{-1.,1.});
  CHECK(std::abs(odd(1e10)*1e20-2./3) < 1e-14);
  CHECK(std::abs(odd(0.)+2.) < 1e-14);
  auto re = kramers_kronig(std::vector{-1.,0.,2.},std::vector{0.,-pi,0.},std::vector{0.},3.);
  CHECK(std::abs(re[0]-3.+std::log(2.)) < 1e-14);
  CHECK(std::abs(semicircle(0.)-Complex(0,-2)) < 1e-15);
  CHECK(std::abs(chain(-2.)+1/std::sqrt(3.)) < 1e-15);
  CHECK_THROWS(chain(1.));
}

TEST_CASE("Steffen interpolates a symmetric cusp without overshoot") {
  Spectrum s({-1.,0.,1.},{0.,1.,0.},{},Interpolation::steffen);
  // The two cubic pieces are 1-2 E^2+|E|^3.
  CHECK(s.continuum(0.5) == 0.625);
  CHECK(s.continuum(-1.1) == 0.);
  CHECK(s.continuum(0.) == 1.);
  CHECK(std::abs(s.moment(0)-7./6) < 1e-15);
  CHECK(std::abs(s.moment(2)-0.2) < 1e-15);
  CHECK(std::abs(s.occupation(0.2)-7./12) < 1e-14);
  CHECK(std::abs(s(0.)-Complex(0,-pi)) < 1e-14);
  CHECK(std::abs(s.weighted(0.,1)+7./6) < 1e-14);
  CHECK(std::abs(s.weighted(1e14,1)*1e28-0.2) < 1e-14);
  CHECK_THROWS(s.weighted(0.,3));
  CHECK_THROWS(s.continuum(NAN));
  CHECK_THROWS(Spectrum({0.,1.},{0.,1.},{},Interpolation::steffen));
}

TEST_CASE("High-frequency truncation includes poles and the complete interpolant") {
  Spectrum s({-2.,0.,1.},{0.,1.,0.},{{3.,Complex(0,0.2)}},Interpolation::steffen);
  const Complex z(-1,6);
  const auto estimate = s.tail(z,8);
  CHECK(std::abs(estimate.value-s(z)) < estimate.truncation_bound);
  CHECK(std::abs(s.tail(z,1).value-s.moment(0)/z) < 1e-15);
  CHECK_THROWS(s.tail(3.,4));
  CHECK_THROWS(s.tail(z,0));
  CHECK_THROWS(s.tail(z,34));
  Spectrum zero({}, {}, {{0.,1.}});
  CHECK(zero.weighted(0.,1) == 0.);
  CHECK(zero.tail(z,2).truncation_bound == 0.);
  CHECK(Spectrum{}.tail(z,1).value == 0.);
  Spectrum edge({0.,1.},{1.,1.});
  CHECK_THROWS(edge(0.));
  CHECK(std::abs(edge.weighted(0.,1)+1.) < 1e-15);
}

TEST_CASE("Fourier convention and thermal endpoints") {
  std::vector<double> t{0,0.3,1.7,2.};
  std::vector<Complex> linear{0,0.3,1.7,2.};
  const Complex iw(0,pi/2);
  CHECK(std::abs(tau_to_iw(t,linear,0)-(-2./iw+2./(iw*iw))) < 1e-14);
  CHECK(std::abs(tau_to_iw(t,linear,0,Statistics::boson)-2.) < 1e-15);
  std::vector<Complex> g{-1./iw,1./iw};
  CHECK(std::abs(iw_to_tau(g,2,2,1)+0.5) < 1e-15);
  CHECK_THROWS(iw_to_tau(g,2,0,0,0,Statistics::boson));
  CHECK(fermi(0,0) == 0.5);
  CHECK(fermi(10,1e-9) == 0.);
  Spectrum pole({}, {}, {{0.,1.}});
  CHECK(pole.occupation(0) == 0.5);
}

TEST_CASE("Two-time retarded data and analytic quench") {
  Quench q({{1.,0.,1.}});
  CHECK(q.retarded(1.,2.) == 0.);
  CHECK(std::abs(q.retarded(2.,2.)-Complex(0,-1)) < 1e-15);
  CHECK(q.at(7.)(2.) == q.time_average()(2.));
  TwoTime data({0.,0.2,2.},{{1.,1.,1.},{2.,2.},{3.}});
  CHECK(data(0,2) == 0.);
  CHECK(data.transform(1,0) == 3.6);
  CHECK_THROWS(data.transform(2,0));
  CHECK_THROWS(TwoTime({0.,1.},{{1.},{2.}}));
  CHECK(diagnose_quench(q,2.)[1].status == Status::not_applicable);
}

TEST_CASE("A stationary zero mode has one-sided retarded and two-sided Keldysh windows") {
  const std::vector<double> t{0.,.25,1.};
  using Table = std::vector<std::vector<Complex>>;
  const Keldysh g(t,Table(3,std::vector<Complex>(3,{0,.25})),Table(3,std::vector<Complex>(3,{0,-.75})));
  CHECK(g.occupation(0) == .25);
  CHECK(g(Component::retarded,0,1) == 0.);
  CHECK(g(Component::advanced,0,1) == Complex(0,1));
  CHECK(diagnose_equal_time(g,1,1e-14,.25).back().status == Status::pass);
  const auto trace = g.wigner_trace(Component::keldysh,.5);
  CHECK(trace.max_lag() == 1.);
  CHECK(trace.transform(0.) == Complex(0,-1));
  CHECK(std::abs(trace.transform(0.,TimeWindow::hann)-Complex(0,-.5)) < 1e-15);
  CHECK(g.wigner_trace(Component::retarded,.5).transform(0.) == Complex(0,-1));
  CHECK(diagnose_window(trace,std::vector{0.},.5,.1)[0].status == Status::inconclusive);
  CHECK_THROWS(trace.truncated(2.));
  CHECK_THROWS(g.wigner_trace(Component::lesser,1.));
  const std::vector<Complex> r{{0,-1},{0,-1}}, l{{0,1},{0,.5}}, h{{0,-1},{0,-1.5}};
  CHECK(diagnose_fdt(std::vector{0.,std::log(3.)},r,l,h,1.).back().status == Status::pass);
}

TEST_CASE("Diagnostics distinguish normalization, positivity, and loss of precision") {
  Spectrum s({}, {}, {{-0.1,1.1},{0.003,-0.1}});
  auto report = diagnose_fermion(s,1e-8,0.,0.);
  CHECK(report[0].status == Status::pass);
  CHECK(report[1].status == Status::fail);
  CHECK(report[1].frequency.value() == 0.003);
  CHECK(report[2].status == Status::fail);
  CHECK(report[3].status == Status::inconclusive);
  const Complex g0(0.2,-0.8), sigma(1.,-0.05);
  CHECK(std::abs(self_energy(g0,dyson(g0,sigma).value).value-sigma) < 1e-14);
  CHECK(self_energy(1.,1.+1e-12).cancellation > 1e12);
  CHECK_THROWS(dyson(1.,1.));
  CHECK_THROWS(broaden(std::vector{Pole{0.,1.}},std::vector{1.},0.1,Kernel::log_gaussian));
}

TEST_CASE("The static term survives cancellation of equal composite correlators") {
  CHECK(improved_self_energy(1.,1.,1e10,1e10,1e20) == 1.);
  CHECK(improved_self_energy(1e20,1.,1e10,1e10,1.) == 1.);
  CHECK_THROWS(improved_self_energy(0.,0.,1.,1.,1.));
}

TEST_CASE("A pair of equal poles at plus and minus t gives Delta=t^2/z") {
  Spectrum band({}, {}, {{-0.5,0.5},{0.5,0.5}});
  const Complex z(0.,1e12);
  const auto stable = lattice_hybridization(band,z);
  CHECK(std::abs(z*stable.value-0.25) < 1e-15);
  CHECK(stable.cancellation < 2.);
  const auto direct = hybridization(z,band(z));
  CHECK(direct.cancellation > 1e14);
  const auto report = diagnose_cancellation(std::vector{1.,1e12},std::vector{stable,direct},1e8);
  CHECK(report[0].status == Status::inconclusive);
  CHECK(report[0].frequency == 1e12);
  CHECK_THROWS_AS(lattice_hybridization(band,0.),std::domain_error);
  CHECK_THROWS_AS(lattice_hybridization(Spectrum{},z),std::invalid_argument);
  CHECK_THROWS_AS(lattice_hybridization(Spectrum({}, {}, {{0.,1.1},{1.,-0.1}}),z),std::invalid_argument);
}

TEST_CASE("Only zeros inside empty spectral intervals give isolated bath poles") {
  Spectrum pair({}, {}, {{1.,0.25},{-1.,0.5},{0.,0.},{-1.,0.25}});
  const auto pole = bath_pole(pair,-1.,1.);
  REQUIRE(pole.has_value());
  CHECK(pole->energy == 0.5);
  CHECK(std::abs(pole->weight-0.75) < 1e-15);
  CHECK_FALSE(bath_pole(pair,-1.,0.5).has_value());
  CHECK_FALSE(bath_pole(pair,0.6,1.).has_value());
  CHECK_THROWS_AS(bath_pole(pair,-2.,0.),std::invalid_argument);
  CHECK_THROWS_AS(bath_pole(pair,0.,0.),std::invalid_argument);
  CHECK_THROWS_AS(bath_pole(pair,NAN,1.),std::invalid_argument);
  CHECK_THROWS_AS(bath_poles(Spectrum{}),std::invalid_argument);
  CHECK_THROWS_AS(bath_poles(Spectrum({}, {}, {{0.,1.1},{2.,-0.1}})),std::invalid_argument);
  CHECK(bath_poles(Spectrum({}, {}, {{1.,1.}})).empty());
}

TEST_CASE("The pole residue is the inverse spectral integral of 1/(x-E)^2") {
  // A(E) = |E|-1 on 1 < |E| < 2; integral at x=0 is 2 log(2)-1.
  Spectrum bands({-2.,-1.,0.,1.,2.},{1.,0.,0.,0.,1.});
  const auto poles = bath_poles(bands);
  REQUIRE(poles.size() == 1);
  CHECK(poles[0].energy == 0.);
  CHECK(std::abs(poles[0].weight-1/(2*std::log(2.)-1)) < 3e-15);
  CHECK_THROWS_AS(bath_pole(bands,-1.5,0.5),std::invalid_argument);
  // A single zero of the density is not an open gap.
  Spectrum cusp({-1.,0.,1.},{1.,0.,1.});
  CHECK(bath_poles(cusp).empty());
  CHECK_THROWS_AS(bath_pole(cusp,-0.1,0.1),std::invalid_argument);
}
