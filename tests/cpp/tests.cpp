// SPDX-License-Identifier: GPL-3.0-or-later
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>
#include <zeleno/zeleno.hpp>
#include <thread>

using namespace zeleno;

TEST_CASE("A returned hybridization owns its temporaries and keeps the sign of the pole") {
  const auto make = [] {
    const GF local(Spectrum::from_poles({{-1.,.75},{1.,.25}}));
    const auto z = GF::frequency();
    return z+.5-local.inverse();
  };
  const auto delta = make();
  const auto d = delta.decompose();
  REQUIRE(d.spectrum().poles().size() == 1);
  CHECK(d.spectrum().poles()[0].energy == doctest::Approx(.5));
  CHECK(d.spectrum().poles()[0].weight.real() == doctest::Approx(.75));
  CHECK(d.linear() == 0.);
  CHECK(d.constant() == 0.);
  // The tail lies below one ulp of z. Pointwise subtraction loses all digits.
  for (auto v : {Complex(-1.),Complex(.2,-.4),Complex(0.,1e12)}) {
    CHECK(std::abs((v-.5)*delta(v)-.75) < 3e-15);
    CHECK(std::abs((v-.5)*d(v)-.75) < 3e-15);
  }
  CHECK_THROWS_AS(delta(.5),std::domain_error);
  CHECK_THROWS_AS(delta.spectrum(),std::domain_error);
  CHECK(delta.high_frequency(2) == std::vector<Complex>{0.,0.,.75,.375});
}

TEST_CASE("Dyson resolvent evaluated as a function and sampled on both frequency axes") {
  const auto z = GF::frequency();
  const GF g = (z-.25-.5/(z+.5)).inverse();
  const auto real = g.to_real({-1.,0.,1.},.125);
  const auto iw = g.to_iw(5,16.);
  for (auto v : matsubara_grid(5,16.,Statistics::fermion,true))
    CHECK(std::abs(g(v)-(v+.5)/((v-.25)*(v+.5)-.5)) < 2e-15);
  CHECK(iw.inverse().beta() == 16.);
  CHECK(real.inverse().eta() == .125);
  CHECK(std::abs(real.inverse().values()[1]-Complex(-.25,.125)+.5/Complex(.5,.125)) < 2e-15);
  CHECK_THROWS_AS((iw+g.to_iw(5,8.)),std::invalid_argument);
  CHECK_THROWS_AS(GF::frequency().to_iw(2,8.,Statistics::boson).inverse(),std::domain_error);
}

TEST_CASE("Separate bands preserve a hard gap through projection and exchange") {
  const Spectrum empty({},{});
  const std::vector<double> y{.4,.4};
  const auto s = Spectrum::from_bands({{{-2,-1},y},{{1,2},y}},{{-.25,.1},{.25,.1}});
  CHECK(s.moment(0) == 1.);
  CHECK(s.continuum(0.) == 0.);
  CHECK(s.continuum_gaps() == std::vector<Interval>{{-1.,1.}});
  CHECK(s.gaps().size() == 3);
  const auto fit = reconstruct_spectrum(.9*s,std::array{1.});
  CHECK(fit.spectrum.continuum(.5) == 0.);
  CHECK(std::abs(fit.spectrum.moment(0)-1.) < 1e-14);
  std::stringstream file;
  write_spectrum(file,s,{{"unit","meV"}});
  SpectrumMetadata labels;
  const auto copy = read_spectrum(file,&labels);
  CHECK(labels.at("unit") == "meV");
  CHECK(copy(Complex(.3,.2)) == s(Complex(.3,.2)));
  const auto poles = bound_states(0.,2.5*copy.without_poles(),-1.,1.,empty);
  REQUIRE(poles.size() == 1);
  CHECK(poles[0].energy == 0.);
  CHECK(std::abs(poles[0].weight-.5) < 1e-14);
}

TEST_CASE("Two integrable edges and a shrinking band") {
  const auto s = Spectrum::from_bands({{{-1,1},{1/pi,1/pi},-.5,-.5}});
  CHECK(std::abs(s(.7)-chain(.7)) < 2e-14);
  CHECK(std::abs(s.weight(-.5,.5)-1./3) < 2e-14);
  const double w = std::ldexp(1.,-20);
  const Spectrum narrow({.25-w,.25+w},{.5/w,.5/w});
  CHECK(narrow.poles().empty());
  CHECK(narrow.moment(0) == 1.);
  CHECK(std::abs(narrow(Complex(.25,1.))-Complex(0,-1.)) < w*w);
}

TEST_CASE("A saddle has no discrete mass and a finite step in the dispersive part") {
  Band band({0.,1.},{.5,.5});
  band.left_log = 1;
  const auto right = Spectrum::from_bands({band});
  const auto s = right+right.reflected();
  CHECK(s.poles().empty());
  CHECK_THROWS_AS(s.continuum(0.),std::domain_error);
  CHECK(std::abs(s.moment(0)-1.) < 1e-14);
  CHECK(std::abs(s.moment(2)-1./9) < 1e-14);
  CHECK(std::abs(s.weight(-.1,.1)-.1*(1+std::log(10.))) < 1e-14);
  CHECK(std::abs(s(1e-10).real()-(pi*pi/4-1e-10)) < 2e-14);
  CHECK(std::abs(right(1.)-pi*pi/12) < 1e-14);
  std::stringstream file;
  write_spectrum(file,s);
  const auto t = read_spectrum(file);
  CHECK(t.bands()[1].right_log == 1);
  CHECK(t(Complex(.01,.02)) == s(Complex(.01,.02)));
}

TEST_CASE("Parallel warnings reach the calling thread once, with the worst sample") {
  static const auto caller = std::this_thread::get_id();
  static std::atomic<int> received;
  static std::atomic<bool> valid;
  received = 0;
  valid = true;
  const auto saved = warning_handler.exchange([](const std::string &message) {
    if (caller != std::this_thread::get_id() || message.find("3 affected; worst index 1") == std::string::npos)
      valid = false;
    ++received;
  });
  const TransformPlan plan(Spectrum({-1.,1.},{-1.,1.}));
  const auto result = plan.evaluate(std::array<Complex,3>{1.e16,1.e18,1.e17},2);
  warning_handler = saved;
  CHECK(received.load() == 1);
  CHECK(valid.load());
  CHECK(std::abs(result[1]*1.e36-2./3) < 1e-15);
}

TEST_CASE("Real densities compose with diagnostics and grid transforms") {
  const std::vector<double> e{-1.,0.,1.}, a{0.,1.,0.};
  const Spectrum s(e,a);
  CHECK(s(0.) == hilbert(e,a,0.));
  CHECK(s(e)[1] == Complex(0.,-pi));
  CHECK(spectral_distance(e,s.density(),s.density()) == 0.);
  CHECK(negative_weight(e,s.density()) == 0.);
  CHECK(negative_weight(e,std::vector<Complex>{1.,-3.,1.}) == 2.25);
  CHECK_THROWS(negative_weight(e,std::vector<Complex>{0.,Complex(1.,.1),0.}));
  CHECK_FALSE(suppression(e,s.density(),.1).suppressed);
  CHECK_THROWS(suppression(e,std::vector<Complex>{0.,Complex(1.,.1),0.},.1));
  const auto p = central_peak(e,s.density(),.25);
  CHECK(p.height == 1.);
  CHECK(p.left == -.75);
  CHECK(p.right == .75);
  CHECK_THROWS(central_peak(e,std::vector<Complex>{0.,Complex(1.,.1),0.}));
  const auto iw = matsubara_grid(4,8.);
  const auto g = s(iw);
  const auto r = self_energy(g,g);
  CHECK(r.value == std::vector<Complex>(4));
  CHECK(diagnose_cancellation(e,self_energy(s(e),s(e)),1e6)[0].status == Status::inconclusive);
}

TEST_CASE("One-sided contour jumps are counted once on each integration panel") {
  const std::vector<double> t{0.,.5,1.};
  const TimeTable l(3,std::vector<Complex>(3,Complex(0.,.5)));
  const TimeTable g(3,std::vector<Complex>(3,Complex(0.,-.5)));
  auto v = g;
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = i+1; j < 3; ++j) v[i][j] = l[i][j];
  const Contour bare(Keldysh(t,l,g),ImaginaryBranch{t,l,g,v,l[0]});
  const auto k = langreth(bare,bare);
  CHECK(k.real()(Component::retarded,2,0) == -1.);
  CHECK(k.real()(Component::retarded,2,2) == 0.);
  CHECK(k.branch()->vertical[2][0] == Complex(0.,.25));
  CHECK(k.branch()->vertical[1][1] == Complex(0.,-.25));
  const auto result = contour_dyson(bare,bare);
  const auto &m = *result.branch();
  CHECK(std::abs(m.vertical[1][1]-m.minus[1]+Complex(0.,1.)) < 1e-15);
  const TwoTime x(t,{{1.,1.,1.},{1.,1.},{1.}});
  CHECK(volterra(x,x)(1,0).real() == doctest::Approx(5./3));
}

TEST_CASE("A causal reconstruction fixes both normalization and dispersion") {
  const Spectrum s({}, {}, {{-1.,-.1},{0.,.7},{1.,.6}});
  const auto fit = reconstruct_spectrum(s,std::array{1.,0.});
  CHECK(std::abs(fit.spectrum.moment(0)-1.) < 1e-11);
  CHECK(std::abs(fit.spectrum.moment(1)) < 1e-11);
  for (const auto &p : fit.spectrum.poles()) CHECK(p.weight.real() >= 0);
  CHECK_THROWS(reconstruct_spectrum(s,std::array{1.,2.}));
  const TransformPlan plan(Spectrum({-1.,0.,1.},{0.,1.,0.}));
  const std::array<Complex,2> w{0.,Complex(0.,1.)};
  const auto result = plan.evaluate(w,2);
  CHECK(std::abs(result[0]-Complex(0.,-pi)) < 1e-15);
  CHECK(std::abs(result[1]-Complex(0.,std::log(2.)-pi/2)) < 1e-15);
}

TEST_CASE("A positive mixture describes all complex frequencies with the same residues") {
  const std::vector<std::vector<Complex>> k{{{.5,-.5},{.2,-.4}},{{-.5,-.5},{-.2,-.4}}};
  const std::array<Complex,2> g{{{.25,-1.},{.1,-.8}}};
  const auto fit = fit_spectral_weights(k,g,2.);
  CHECK(fit.weights[0] == doctest::Approx(1.25));
  CHECK(fit.weights[1] == doctest::Approx(.75));
  CHECK(fit.max_pull < 1e-15);
  CHECK(fit.gap < 1e-14);
  CHECK_THROWS_AS(fit_spectral_weights(k,g,2.,{},0.,1e-10,1),std::runtime_error);
  CHECK_THROWS_AS(fit_spectral_weights(k,g,2.,std::array{1.,0.}),std::invalid_argument);
  CHECK_THROWS_AS(fit_spectral_weights(k,g,-1.),std::invalid_argument);
}

TEST_CASE("Thermal endpoints count the exterior mass, but not static Bose fluctuations") {
  const Spectrum s({-1.,0.,1.},{0.,0.,0.});
  const std::array<Complex,3> c{0.,0.,.5};
  CHECK(std::abs(completed_occupation(s,.2,c)-.5) < 1e-14);
  CHECK(std::abs(completed_imaginary_time(s,0.,5.,c)+.5) < 1e-14);
  CHECK(s.boson_time(5.,5.,.3) == -.3);
  CHECK_THROWS(Spectrum({}, {}, {{0.,1.}}).boson_time(0.,1.));
  const PowerBand edge(-1.,1.,-.5);
  CHECK(std::abs(edge.occupation(0.)-std::sqrt(.5)) < 1e-15);
  CHECK(std::abs(edge(0.).imag()+pi/std::sqrt(8.)) < 1e-14);
}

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

TEST_CASE("A rounded reciprocal can hide a nonzero sampled bath") {
  const double d = 0x1p-28;
  const auto r = hybridization(1+d,1-d);
  CHECK(std::abs(r.value/(-d*d/(1-d))-1.) < 1e-15);
  CHECK(r.cancellation > 1e17);
  CHECK(attainable_digits(r.cancellation) == 0.);
  CHECK(std::abs(attainable_digits(1e8,1e-10)-2.) < 1e-15);
  const auto zero = hybridization(Complex(0,2),Complex(0,-.5));
  CHECK(zero.value == 0.);
  CHECK(std::isinf(zero.cancellation));
  CHECK_THROWS_AS(hybridization(1.,0.),std::domain_error);
  CHECK_THROWS_AS(hybridization(NAN,1.),std::invalid_argument);
  CHECK_THROWS_AS(hybridization(1.,INFINITY),std::invalid_argument);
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
