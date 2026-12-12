#include <zeleno/uncertainty.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<std::vector<zeleno::Complex>> bins;
  for (const auto &[g,f] : zeleno::read_table<double,double>("input.dat")) bins.push_back({g,f});
  if (bins.size() < 2) return 1;
  const auto r = zeleno::jackknife([](const auto &m) {
    return std::vector{m[0],m[1]/m[0]};
  }, bins);
  std::cout << std::setprecision(16) << r.error[0] << ' '
            << r.value[1].real() << ' ' << r.error[1] << '\n';
}
