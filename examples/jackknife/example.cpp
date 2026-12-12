#include <zeleno/uncertainty.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<std::vector<zeleno::Complex>> bins;
  for (double g, f; input >> g >> f;) bins.push_back({g,f});
  if (!input.eof() || bins.size() < 2) return 1;
  const auto r = zeleno::jackknife([](const auto &m) {
    return std::vector{m[0],m[1]/m[0]};
  }, bins);
  std::cout << std::setprecision(16) << r.error[0] << ' '
            << r.value[1].real() << ' ' << r.error[1] << '\n';
}
