#include <zeleno/completion.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> x;
  std::vector<zeleno::Complex> a, c{0.,0.,.25};
  for (const auto &[e,y] : zeleno::read_table<double,double>("input.dat")) {
    x.push_back(e);
    a.push_back(y);
  }
  zeleno::Spectrum s(x,a);
  for (auto z : std::vector<zeleno::Complex>{-1.,0.,1.,{0.,1.}}) {
    const auto g = zeleno::completed_transform(s,z,c).value;
    std::cout << std::setprecision(16) << z.real() << ' ' << z.imag()
              << ' ' << g.real() << ' ' << g.imag() << '\n';
  }
  std::cout << "# occupation: " << zeleno::completed_occupation(s,.25,c)
            << " beta minus: " << zeleno::completed_imaginary_time(s,4.,4.,c) << '\n';
}
