#include <zeleno/completion.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> x;
  std::vector<zeleno::Complex> a, c{0.,0.,.25};
  for (double e, y; input >> e >> y;) {
    x.push_back(e);
    a.push_back(y);
  }
  if (!input.eof() || x.empty()) return 1;
  zeleno::Spectrum s(x,a);
  for (auto z : std::vector<zeleno::Complex>{-1.,0.,1.,{0.,1.}}) {
    const auto g = zeleno::completed_transform(s,z,c).value;
    std::cout << std::setprecision(16) << z.real() << ' ' << z.imag()
              << ' ' << g.real() << ' ' << g.imag() << '\n';
  }
  std::cout << "# occupation: " << zeleno::completed_occupation(s,.25,c)
            << " beta minus: " << zeleno::completed_imaginary_time(s,4.,4.,c) << '\n';
}
