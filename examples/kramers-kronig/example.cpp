#include <zeleno/hilbert.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> energy, imaginary;
  for (double e, y; input >> e >> y;) {
    energy.push_back(e);
    imaginary.push_back(y);
  }
  auto re = zeleno::kramers_kronig(energy, imaginary, std::vector{0.});
  std::cout << std::setprecision(16) << re.front() << '\n';
}
