#include <zeleno/matrix_chain.hpp>
#include <zeleno/matrix_causality.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const zeleno::Complex i(0,1);
  zeleno::Matrix a(2,2), b = zeleno::Matrix::Ones(2,2);
  a << 1.,i,-i,1.;
  const zeleno::MatrixSpectrum s({-1.,1.},{a,b},{{2.,a}});
  const auto d = zeleno::matrix_discretize(s,std::vector<double>{-1.,1.});
  const zeleno::MatrixStar star = zeleno::matrix_star(d);
  const zeleno::BlockChain chain = zeleno::matrix_to_chain(star);
  const auto short_chain = chain.truncated(1);
  if (chain.hopping().at(0).rows() != 1) return 1;
  std::vector<zeleno::Complex> points;
  std::vector<zeleno::Matrix> values;
  for (auto [omega] : zeleno::read_table<double>("input.dat")) {
    const auto w = i*omega;
    for (auto r : {star(w),star.spectrum()(w),chain.spectrum()(w)})
      if ((r-d(w)).norm() > 1e-12) return 1;
    points.push_back(w);
    values.push_back(chain(w));
    const auto y = values.back()(0,0);
    std::cout << std::setprecision(16) << omega << ' ' << y.real() << ' '
              << y.imag() << ' ' << short_chain(w)(0,0).imag() << '\n';
  }
  const std::vector<zeleno::Matrix> m{s.moment(0),s.moment(1),s.moment(2)};
  using zeleno::Status;
  if (zeleno::matrix_check_causality(points,values).status != Status::pass) return 1;
  for (auto p : zeleno::matrix_check_moments(m,zeleno::Interval{-1,2}))
    if (p.status != Status::pass) return 1;
  for (auto p : zeleno::matrix_check_samples(zeleno::MatrixGF(d),points,values))
    if (p.status != Status::pass) return 1;
  const std::vector<zeleno::Matrix> dm{d.moment(0),d.moment(1),d.moment(2)};
  for (auto p : zeleno::matrix_check_joint(points,values,dm,{},{},{},1e-12))
    if (p.status != Status::pass) return 1;
  zeleno::Matrix swap(2,2);
  swap << 0.,1.,1.,0.;
  std::vector<double> omega;
  for (auto w : points) omega.push_back(w.imag());
  if (zeleno::matrix_check_symmetry(omega,values,swap).status != Status::fail) return 1;
}
