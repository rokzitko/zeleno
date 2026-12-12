#include <zeleno/nrg.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<zeleno::AdaptiveRun> runs;
  for (const auto &[z,e,s,w,elastic] : zeleno::read_table<double,double,double,double,double>("input.dat"))
    runs.push_back({z,2.,.1,1.,"spectrum",false,{{e,s,w}},elastic});
  const std::vector<double> x{-.1,0.,.05,.1,.15};
  const auto first = zeleno::adaptive_broaden(runs,x,1.);
  const auto final = zeleno::adaptive_convolve(runs,x,1.,.03,zeleno::Convolution::fermi_derivative);
  std::cout << "# elastic weight: " << first.elastic.real() << '\n';
  for (size_t i = 0; i < x.size(); ++i)
    std::cout << std::setprecision(16) << x[i] << ' ' << first.density[i].real()
              << ' ' << final[i].real() << '\n';
}
