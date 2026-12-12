// SPDX-License-Identifier: GPL-3.0-or-later
#include <doctest/doctest.h>
#include <zeleno/nrg.hpp>

using namespace zeleno;

TEST_CASE("Thermally smeared ramp with constant continuation") {
  const std::vector<double> x{-1.,1.};
  const std::vector<Complex> y{0.,Complex(2.,-4.)};
  const auto a = thermal_convolve(x,y,.5);
  const double left = .5*(std::log(2.)-std::log1p(std::exp(-4.)));
  CHECK(std::abs(a[0]-Complex(left,-2*left)) < 1e-15);
  CHECK(std::abs(a[0]+a[1]-y[1]) < 1e-15);
  CHECK_THROWS(thermal_convolve(x,y,0.));
}

TEST_CASE("Twist averaging preserves signed moments, including empty runs") {
  const std::vector<std::vector<Pole>> runs{{{2.,1e16},{2.,Complex(1.,-2.)},{2.,-1e16},{-1.,-0.5}},{}};
  const auto poles = z_average(runs);
  REQUIRE(poles.size() == 2);
  CHECK(poles[0].energy == -1.);
  CHECK(poles[1].weight == Complex(0.5,-1.));
  CHECK(Spectrum({}, {}, poles).moment(1) == Complex(1.25,-2.));
  CHECK_THROWS(z_average({}));
}

TEST_CASE("NRG crossover and thermal width conventions") {
  const std::vector<double> x{-1.,0.,1.};
  const std::vector<Pole> poles{{0.,Complex(1.,2.)}};
  const auto peak = nrg_broaden(poles,x,0.3,1.,Crossover::peak);
  const auto output = nrg_broaden(poles,x,0.3,1.,Crossover::output);
  CHECK(std::abs(peak[0]-poles[0].weight*std::exp(-1.)/std::sqrt(pi)) < 1e-15);
  CHECK(output[0] == 0.);
  CHECK(output[1] == peak[1]);
  CHECK(output[2] == 0.);
  const auto f = nrg_convolve(x,peak,0.25,Convolution::fermi_derivative);
  CHECK(f == peak);
  CHECK_THROWS(nrg_broaden(poles,x,0.3,0.,Crossover::peak));
  CHECK_THROWS(nrg_convolve(x,peak,-1.,Convolution::gaussian));
}

TEST_CASE("Adaptive spectra distinguish an elastic pole from a narrow logarithmic line") {
  const std::vector<double> x{1.,0.,-1.,1.};
  std::vector<AdaptiveRun> runs{{0.25,2.,0.1,1.,"test",true,{{1.,0.2,2.}},Complex(0.,2.)},
                                {0.75,2.,0.1,1.,"test",true,{},0.}};
  const auto result = adaptive_broaden(runs,x,1.);
  CHECK(result.elastic == Complex(0.,1.));
  CHECK(result.density[0] == result.density[3]);
  CHECK(std::abs(result.density[0]-std::exp(-0.025*0.025)/(0.1*std::sqrt(pi))) < 1e-14);
  CHECK(result.density[1] == 0.);
  CHECK(result.density[2] == 0.);
  const auto g = adaptive_convolve(runs,x,1.,0.1,Convolution::gaussian);
  CHECK(std::abs(g[1].imag()-10/std::sqrt(2*pi)) < 1e-14);
  CHECK(g[0].real() > 0.);
  CHECK(g[2].real() == 0.);
  runs[0].bins[0].sensitivity = 0.;
  CHECK_THROWS(adaptive_broaden(runs,x,1.));
  runs[0].bins.clear();
  runs[1].z = 0.25;
  CHECK_THROWS(adaptive_broaden(runs,x,1.));
}
