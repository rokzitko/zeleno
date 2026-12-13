#include <zeleno/matrix_spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  const auto [a,b,e,w] = zeleno::read_table<double,double,double,double>("input.dat").at(0);
  const Matrix unit = Matrix::Identity(4,4);
  Matrix q(4,4);
  q << 0,0,0,1, 0,0,-1,0, 0,-1,0,0, 1,0,0,0;
  const Matrix p = (unit+q)/2., host = (1-w)*p/(b-a);
  const zeleno::MatrixSpectrum right = zeleno::MatrixSpectrum::from_bands(
    {{{a,b},{host,host}}},{{e,w*p}});
  const zeleno::MatrixSpectrum s = right+right.particle_hole();
  const auto [lo,hi] = s.continuum_gaps().at(0);
  if (s.support().size() != 4 || s.continuum_support().size() != 2 ||
      s.gaps().size() != 3 || s.poles_in(lo,hi).size() != 2 ||
      (s.moment(0)-unit).norm() > 1e-14) return 1;
  const auto line = s.pole_weight(0,a), bulk = s.continuum_weight(0,b);
  const auto occupied = s.restrict(-b,0);
  const auto rotated = s.nambu_rotated(zeleno::pi/2);
  std::cout << std::setprecision(16) << s.weight(lo,hi)(0,0).real() << ' '
            << line(0,3).real() << ' ' << bulk(0,3).real() << ' '
            << occupied.moment(0)(0,3).real() << ' '
            << rotated.pole_weight(0,a)(0,3).imag() << '\n';
  const zeleno::MatrixSpectrum lines = right.only_poles();
  const zeleno::MatrixSpectrum zero = lines.shifted(-e);
  const zeleno::MatrixSpectrum pair = zero+zero.particle_hole();
  const zeleno::MatrixSpectrum crossing = pair.merge_poles();
  const auto anomalous = crossing.moment(0)(0,3);
  std::cout << crossing.poles().size() << ' ' << crossing.broadened(0,.1)(0,0).real()
            << ' ' << s.without_poles().moment(0)(0,0).real() << ' '
            << anomalous.real() << ' ' << anomalous.imag() << '\n';
}
