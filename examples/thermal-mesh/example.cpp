#include <zeleno/diagnostics.hpp>
#include <zeleno/nrg.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> x;
  std::vector<zeleno::Complex> a;
  for (const auto &[e,y] : zeleno::read_table<double,double>("input.dat")) {
    x.push_back(e);
    a.push_back(y);
  }
  const double width = .2;
  const auto report = zeleno::diagnose_thermal_mesh(x,width,1.);
  std::cout << "# largest spacing / sigma: " << *report[0].value << '\n';
  const auto cell = zeleno::nrg_convolve(x,a,width,zeleno::Convolution::fermi_derivative);
  const auto smooth = zeleno::thermal_convolve(x,a,width);
  for (size_t i = 0; i < x.size(); ++i)
    std::cout << std::setprecision(16) << x[i] << ' ' << cell[i].real() << ' '
              << smooth[i].real() << '\n';
}
