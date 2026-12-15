#include <zeleno/matrix_diagrams.hpp>
#include <zeleno/table.hpp>
#include <iostream>

int main() {
  const zeleno::Complex i(0,1);
  zeleno::Matrix a(2,2), b = zeleno::Matrix::Ones(2,2);
  a << 1.,-i,i,1.;
  const zeleno::MatrixSpectrum x({}, {}, {{-1.,a}}), y({}, {}, {{2.,b}});
  for (auto [q] : zeleno::read_table<double>("input.dat")) {
    zeleno::Matrix v(1,4), u(1,8);
    v << 1.,0.,i*q,0.;
    u << 1.,i*q,0.,0.,0.,0.,0.,0.;
    const auto ph = zeleno::matrix_particle_hole(x,y,v,0.);
    const auto pp = zeleno::matrix_particle_pair(y,y,v,0.);
    const auto mix = zeleno::matrix_fermion_boson(y,y,v,0.);
    const auto sigma = zeleno::matrix_second_order(y,y,x,u,0.);
    std::cout << q;
    for (auto s : {&ph.spectrum,&pp.spectrum,&mix,&sigma})
      std::cout << ' ' << s->moment(0)(0,0).real();
    std::cout << '\n';
  }
}
