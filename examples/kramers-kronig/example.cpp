#include <zeleno/hilbert.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() try {
  std::vector<double> energy, imaginary;
  for (const auto &[e,y] : zeleno::read_table<double,double>("input.dat")) {
    energy.push_back(e);
    imaginary.push_back(y);
  }
  auto re = zeleno::kramers_kronig(energy, imaginary, std::vector{0.});
  std::cout << std::setprecision(16) << re.front() << '\n';
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
