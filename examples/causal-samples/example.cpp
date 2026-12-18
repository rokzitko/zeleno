#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto s = zeleno::Spectrum::from_poles({{-1,.5},{1,.5}});
  const std::vector<zeleno::Complex> m{s.moment(0),s.moment(1),s.moment(2)};
  using zeleno::Status;
  for (auto p : zeleno::check_moments(m,zeleno::Interval{-1,1}))
    if (p.status != Status::pass) return 1;
  if (zeleno::check_moments(m,zeleno::Interval{-.9,.9}).back().status != Status::fail)
    return 1;
  const auto d = zeleno::pick_disk(std::vector<zeleno::Complex>{{0,1}},
                                  std::vector<zeleno::Complex>{{0,-.5}},{0,3});
  if (std::abs(d.center+zeleno::Complex(0,7./30)) > 1e-15 || std::abs(d.radius-1./15) > 1e-15)
    return 1;
  for (auto [y,error] : zeleno::read_table<double,double>("input.dat")) {
    std::vector<zeleno::Complex> z{{0,1},{0,3}}, g{{0,-.5},{0,y}};
    const auto p = zeleno::check_causality(z,g,std::vector<double>{error,error});
    const auto w = zeleno::pick_witness(z,g,std::vector{error,error});
    if (std::abs(w.value-*p.value) > 1e-15 || (w.status == Status::fail) != (y == -.1)) return 1;
    const auto h = zeleno::check_stieltjes(std::vector{1.,3.},g,1,std::vector{error,error}).back();
    if (std::abs(*h.value-(-3*y-.5)/4) > 1e-15 || (h.status == Status::fail) != (y == -.1)) return 1;
    const auto joint = zeleno::check_joint(z,g,m,{},std::vector<double>{error,error}).back();
    z.insert(z.begin(),0.);
    g.insert(g.begin(),0.);
    const auto obs = zeleno::check_samples(zeleno::GF(s),z,g);
    std::cout << std::setprecision(16) << y << ' ' << *p.value << ' '
              << *obs.back().value << ' ' << (p.status == Status::fail) << ' '
              << (p.status == Status::inconclusive) << ' ' << (joint.status == Status::fail) << '\n';
  }
}
