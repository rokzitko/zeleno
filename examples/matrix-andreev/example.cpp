#include <zeleno/matrix_spectrum.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  const auto [d,b,level,v2,n] =
    zeleno::read_table<double,double,double,double,int>("input.dat").at(0);
  Matrix h(2,2), tx(2,2);
  h << level,0,0,-level;
  tx << 0,1,1,0;
  const auto lead = [&](double sign) {
    std::vector<double> x;
    std::vector<Matrix> y;
    for (int i = 0; i <= n; ++i) {
      const double e = d+(b-d)*i/n;
      x.push_back(e);
      y.push_back(v2*(e*Matrix::Identity(2,2)-sign*d*tx)/
                  (zeleno::pi*std::sqrt((e+d)*(e+b))));
    }
    return zeleno::MatrixSpectrum::from_bands({{x,y,-.5,-.5}});
  };
  const zeleno::MatrixSpectrum negative = lead(-1);
  const auto bath = lead(1)+negative.reflected();
  for (const auto &[e,w] : zeleno::matrix_bound_states(h,bath,-d,d))
    std::cout << std::setprecision(16) << e << ' ' << w(0,0).real()
              << ' ' << w(0,1).real() << '\n';
}
