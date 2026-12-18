// SPDX-License-Identifier: GPL-3.0-or-later
#include <doctest/doctest.h>
#include <zeleno/zeleno.hpp>

using namespace zeleno;

TEST_CASE("One exact sample and the mass constrain a second frequency") {
  // X=1/(1+E^2) has mean 1/2. For Y=3X/(1+8X), the chord and
  // Jensen's inequality give 1/6 <= mean Y <= 3/10.
  const std::vector<Complex> w{{0.,1.}}, g{{0.,-.5}};
  const auto d = pick_disk(w,g,{0.,3.});
  CHECK(std::abs(d.center-Complex(0.,-7./30)) < 2e-16);
  CHECK(std::abs(d.radius-1./15) < 1e-16);
  const auto same = pick_disk(w,g,w.front());
  CHECK(same.center == g.front());
  CHECK(same.radius == 0.);
  const auto mass = pick_disk({},{},{-1.,2.},3.);
  CHECK(mass.center == Complex(0.,-.75));
  CHECK(mass.radius == .75);
  CHECK_THROWS(pick_disk(w,g,w.front(),.5)); // singular even at a known point
  CHECK_THROWS(pick_disk(w,g,{1.,0.}));
}

TEST_CASE("A fixed Pick direction excludes uncertain samples") {
  const std::vector<Complex> w{{0.,1.},{0.,3.}}, g{{0.,-.5},{0.,-.1}};
  const auto p = pick_witness(w,g,std::vector{.03,.03});
  // P = [[30,9],[9,2]]/60. Its determinant stays negative even
  // with errors .03: the product 3*(-Im G(3i)) cannot reach -Im G(i).
  CHECK(std::abs(p.value-(16-std::sqrt(277.))/60) < 1e-15);
  CHECK(p.status == Status::fail);
  CHECK(pick_witness(w,g,std::vector{.05,.05}).status == Status::inconclusive);
  CHECK(pick_witness(w,g,{},.02).status == Status::pass);
  CHECK(std::abs(std::norm(p.direction[0])+std::norm(p.direction[1])-1.) < 1e-15);
  CHECK(std::abs((p.coefficients[0]*g[0]+p.coefficients[1]*g[1]).real()-p.value) < 1e-15);
  CHECK(std::abs(p.bound-.03*(std::abs(p.coefficients[0])+std::abs(p.coefficients[1]))) < 1e-16);
  CHECK_THROWS(pick_witness(w,g,std::vector{.03}));
}

TEST_CASE("Vertical-line positivity detects curvature missed by adjacent pairs") {
  // eta (-Im G) = .5, .6, .84 increases, but its slopes in eta^2
  // increase as well: 1/30 followed by .048, violating concavity.
  const std::vector<double> h{1.,2.,3.};
  const std::vector<Complex> g{{1.,-.5},{0.,-.3},{-1.,-.28}};
  const auto tests = check_stieltjes(h,g);
  REQUIRE(tests.size() == 5);
  for (size_t j = 0; j < 4; ++j) CHECK(tests[j].status == Status::pass);
  CHECK(tests[4].status == Status::fail);
  CHECK(*tests[4].frequency == 1.);
  CHECK(std::abs(*tests[4].value+.22/30) < 1e-16);
  CHECK(check_stieltjes(h,g,2,std::vector{0.,.02,0.}).back().status == Status::inconclusive);
  CHECK(check_stieltjes(h,g,2,{},.01).back().status == Status::pass);
  CHECK_THROWS(check_stieltjes(h,g,2,std::vector{0.,1.}));
  CHECK_THROWS(check_stieltjes(std::vector{1.,1.,2.},g));
}

TEST_CASE("Joint moments and samples restrict a single positive measure") {
  const std::vector<Complex> w{{0,1},{0,3}}, g{{0,-.5},{0,-.25}}, m{1.,0.,1.};
  CHECK(check_causality(w,g).status == Status::pass);
  CHECK(check_joint(w,g,m).back().status == Status::fail);
  CHECK(check_joint(w,g,m,{},std::vector{0.,.05}).back().status == Status::inconclusive);
  const std::vector<Complex> atom{{0,-.5},{0,-.3}};
  for (auto f : check_joint(w,atom,m,Interval{-2,2})) CHECK(f.status == Status::pass);
  // (1-x^2) dA vanishes identically. The first sample is exact, but
  // the rounded -0.3i makes the sign of this zero matrix unresolved.
  for (auto f : check_joint(std::span(w).first(1),std::span(atom).first(1),m,Interval{-1,1}))
    CHECK(f.status == Status::pass);
  CHECK(check_joint(w,atom,m,Interval{-1,1},std::vector{0.,1e-16}).back().status == Status::inconclusive);
  const auto b = spectral_bounds(std::vector{1.,3.},atom,1.,{},true,1.,1.,1.);
  CHECK(b.window.first == 1.);
  CHECK(b.pole.second < 1e-13);
  CHECK(*b.gap_upper == doctest::Approx(1.));
  const auto n = occupation_bounds(atom,pi,1.,0.);
  CHECK(n.first <= .5);
  CHECK(n.second >= .5);
  CHECK_THROWS(spectral_bounds(std::vector{1.},atom,.5));
}

TEST_CASE("Thermal impurity audit and conditional pinning") {
  const GF g(Spectrum::from_poles({{-1,.5},{1,.5}})), d(0.);
  const auto sigma = 1.+1./GF::frequency();
  ImpurityParameters p{2.,-1.,4.,.5,.5/(1+std::exp(4.))};
  p.particle_hole = true;
  for (const auto &f : audit_impurity(g,sigma,d,p)) CHECK(f.status != Status::fail);
  CHECK(check_friedel(Complex(0,-2),.5,.5,0.,true,true).status == Status::pass);
  CHECK(check_friedel(Complex(0,-2),.5,.5,0.,false,true).status == Status::not_applicable);
  const Conventions ev({{"unit","eV"},{"spin","per_spin"}}), mev({{"unit","meV"},{"spin","per_spin"}});
  const RealFrequencyGF x({-1.,1.},{1.,2.},Statistics::fermion,0.,ev);
  const RealFrequencyGF y({-1.,1.},{1.,2.},Statistics::fermion,0.,mev);
  CHECK_THROWS(x+y);
  CHECK_THROWS(x.dyson(y));
  CHECK_THROWS(y.self_energy(x));
  std::ostringstream stream;
  write_gf(stream,x.inverse());
  CHECK(stream.str().starts_with("# zeleno-v2 "));
}

TEST_CASE("A continuum approaches the cut from inside, a delta samples it exactly") {
  const auto s = Spectrum::from_bands({Band({0.,1.},{1.,1.},0.,-.5,Interpolation::linear,{},0,1)},
                                      {{1.,Complex(2.,-3.)}});
  // Integral of -log(x)/sqrt(x) on (0,1) is 4.
  CHECK(std::abs(s.integrate([](double e) { return e < 1 ? 1. : 0.; },{1.})-4.) < 2e-14);
  CHECK(s.integrate([](double e) { return e == 1 ? 1. : 0.; }) == Complex(2.,-3.));
  const Spectrum uniform({0.,1.},{1.,1.});
  const auto v = uniform.integrate([](double e) { return std::sqrt(std::abs(e-.25)); },{.25});
  CHECK(std::abs(v-(1+3*std::sqrt(3.))/12) < 1e-12);
}

TEST_CASE("Singular continuum and zero mode in the same thermal split") {
  const auto right = Spectrum::from_bands({Band({0.,1.},{.125,.125},-.5)});
  const auto s = right + right.reflected() + Spectrum::from_poles({{0,.5}});
  CHECK(std::abs(s.integrate([](double e) { return e*e; })-.1) < 2e-15);
  const auto [occupied,empty] = s.thermal_split(0.);
  CHECK(occupied.moment(0).real() == doctest::Approx(.5));
  CHECK(occupied.poles().front().weight == .25);
  const auto pairs = convolve(empty,empty);
  CHECK(pairs.poles().front().weight == .0625);
  // For 0<w<1 the continuum pair integrates to B(1/2,1/2).
  CHECK(std::abs(pairs.continuum(.25)-(pi/64+.125)) < 1e-12);
  CHECK(std::abs(pairs.moment(0)-.25) < 2e-6);
  CHECK_THROWS(s.integrate([](double) { return NAN; }));
}

TEST_CASE("Lehmann matrix elements, degenerate transitions and equal-time sums") {
  const std::vector<double> e{2.,2.,3.};
  const OperatorTable op{{0.,Complex(0,1),2.},{0.,0.,0.},{0.,0.,0.}};
  const auto r = lehmann(e,op,INFINITY,Statistics::boson);
  CHECK(r.static_weight == .5);
  CHECK(r.spectrum.moment(0) == 2.);
  const auto f = lehmann(e,op,INFINITY);
  CHECK(f.spectrum.moment(0) == 3.);
  const auto z = GF::frequency();
  const auto g = (z-.5).inverse();
  const double n = 1/(1+std::exp(2.));
  CHECK(std::abs(matsubara_sum(g,4.)-n) < 2e-15);
  CHECK(std::abs(matsubara_sum_product(g,g,4.)+4*n*(1-n)) < 2e-14);
  CHECK(std::abs(bubble(g,g,4.,1)) < 2e-14);
  CHECK_THROWS(matsubara_sum(z,4.));
}

TEST_CASE("Chain coefficients and spectral measures at a large common energy offset") {
  const double c = 1.e8;
  const Spectrum s({c-1,c+1},{.5,.5});
  const auto star = discretize(s,std::vector<double>{c-1,c,c+1});
  CHECK(star.poles().front().energy == c-.5);
  const auto chain = to_chain(star);
  CHECK(chain.onsite()[0] == c);
  CHECK(chain.hopping()[0] == doctest::Approx(.5));
  CHECK(chain(c) == 0.);
  CHECK(std::abs(chain(Complex(c,1)) - Complex(0,-.8)) < 1e-15);
  CHECK(wasserstein_distance(star,s) == doctest::Approx(.25));
  const auto p = star.compress_poles(1.);
  REQUIRE(p.poles().size() == 1);
  CHECK(p.poles()[0].energy == c);
  CHECK(moment_distance(star,p,2,1.,c) == 0.);
}

TEST_CASE("Gauss quadrature and adaptive Dyson reconstruction") {
  const Spectrum flat({-1.,1.},{.5,.5});
  const auto rule = gauss_quadrature(flat,8);
  for (int j = 0; j < 16; ++j)
    CHECK(std::abs(rule.moment(j)-(j%2 ? 0. : 1./(j+1))) < 5e-15);
  const GF g(Spectrum({-2.,-1.,1.,2.},{1.,0.,0.,1.}));
  const GF inv = g.inverse().decompose_adaptive({},1e-9,1e-6);
  REQUIRE(inv.spectrum().poles().size() == 1);
  CHECK(std::abs(inv.spectrum().poles()[0].weight+1/(2*std::log(2.)-1)) < 2e-14);
  CHECK(gf_distance(inv,g.inverse(),std::vector<Complex>{{0.,.5},{.6,.3}}) < 2e-6);
}

TEST_CASE("Threshold atom, marginal continuum and derivative at a removable zero") {
  const auto edge = Spectrum::from_bands({{{0.,1.},{3.,3.},2.}});
  const auto roots = embedded_zeros(edge,1.5);
  REQUIRE(roots.size() == 1);
  CHECK(roots.front().weight == doctest::Approx(.25));
  const auto linear = Spectrum({-1.,0.,1.},{1.,0.,1.});
  const auto inv = GF(linear).inverse().decompose_adaptive();
  CHECK(inv.spectrum().poles().empty());
  CHECK(std::abs(inv.spectrum().moment(0)+.5) < 1e-5);
  CHECK(std::abs(1e-9*inv(Complex(0,1e-9)).imag()-1/std::log1p(1e18)) < 1e-6);
  const GF g(Spectrum::from_poles({{0,.5},{1,.5}}));
  CHECK(g.inverse().derivative(0.) == 2.);
}

TEST_CASE("A rounded threshold integral is not evidence of an atom") {
  // The exact inverse moment is 1/12, not representable in binary64.
  const auto beta = Spectrum::from_bands({{{0.,1.},{1.,1.},2.,2.}});
  CHECK_THROWS_AS(embedded_zeros(beta,-beta(0.).real()),std::runtime_error);
  // The squared width can also lose the detuning before integration.
  const auto edge = Spectrum::from_bands({{{0.,.9},{1.,1.},2.}});
  const double level = .5*(.9*.9);
  CHECK_THROWS_AS(embedded_zeros(edge,level),std::runtime_error);
  CHECK((GF::frequency()-level-GF(edge))(0.) == .5*std::fma(.9,.9,-.9*.9));
  // A nonunit line has a removable inverse zero, even in a sum.
  const auto inv = GF(Spectrum::from_poles({{.1,.7}})).inverse();
  const Complex z(.1,1e-25);
  CHECK(std::abs((inv+0.)(z)-Complex(0.,z.imag()/.7)) < 1e-39);
}

TEST_CASE("Consistency constraints and observable errors for a mixed bath") {
  const std::vector<Complex> z{{0.,1.},{0.,3.}}, y{{0.,-.5},{0.,-.1}};
  CHECK(check_causality(z,y).status == Status::fail);
  CHECK(check_causality(z,y,std::vector<double>{.03,.03}).status == Status::inconclusive);
  CHECK(check_moments(std::vector<Complex>{1.,0.,2.},Interval{-1,1}).back().status == Status::fail);
  const Spectrum s({-1.,1.},{.25,.25},{{0.,.5}});
  const auto c = compress(s,z,1e-3,.5);
  for (size_t j = 0; j < z.size(); ++j) {
    CHECK(std::abs(c.spectrum(z[j])-s(z[j])) <= c.bounds[j]);
    CHECK(c.bounds[j] <= 1e-3);
  }
  CHECK(c.spectrum.pole_weight(0.,1e-6) == .5);
  CHECK(std::abs(c.spectrum.occupation(.5)-.5) <= c.occupation_bound);
  const auto p = Spectrum::from_poles({{0.,1.}});
  CHECK(particle_hole(p,p,1.).static_weight == .25);
  CHECK(particle_pair(p,p,1.).spectrum.poles().empty());
  CHECK(second_order(p,p,p,2.,1.).moment(0) == 1.);
  CHECK(fermion_boson(p,Spectrum(),1.,.5).moment(0) == .5);
}
