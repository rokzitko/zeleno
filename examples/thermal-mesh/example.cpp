#include <zeleno/diagnostics.hpp>
#include <zeleno/nrg.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> x;
  std::vector<zeleno::Complex> a;
  for (double e, y; input >> e >> y;) {
    x.push_back(e);
    a.push_back(y);
  }
  if (!input.eof() || x.empty()) return 1;
  const double width = .2;
  const auto report = zeleno::diagnose_thermal_mesh(x,width,1.);
  std::cout << "# largest spacing / sigma: " << *report[0].value << '\n';
  const auto cell = zeleno::nrg_convolve(x,a,width,zeleno::Convolution::fermi_derivative);
  const auto smooth = zeleno::thermal_convolve(x,a,width);
  for (size_t i = 0; i < x.size(); ++i)
    std::cout << std::setprecision(16) << x[i] << ' ' << cell[i].real() << ' '
              << smooth[i].real() << '\n';
}
