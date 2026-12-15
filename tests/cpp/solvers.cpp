// SPDX-License-Identifier: GPL-3.0-or-later
#include <doctest/doctest.h>
#include <zeleno/zeleno.hpp>

using namespace zeleno;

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
