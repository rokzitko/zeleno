#include <zeleno/analysis.hpp>
#include <zeleno/uncertainty.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Complex;
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> w;
  for (int j = -3; j <= 3; ++j) w.push_back(j/8.);
  std::vector<std::vector<Complex>> bins;
  for (double a; input >> a;) {
    auto &g = bins.emplace_back();
    for (double x : w) g.push_back(1./(Complex(x,.25)-a*Complex(-2*x,-.01-x*x)));
  }
  if (!input.eof() || bins.size() < 2) return 1;
  const auto result = zeleno::jackknife([&](const auto &mean) {
    std::vector<Complex> sigma;
    for (size_t j = 0; j < w.size(); ++j)
      sigma.push_back(zeleno::self_energy(1./Complex(w[j],.25),mean[j]).value);
    const auto fit = zeleno::low_energy(w,sigma,.375);
    return std::vector<Complex>{fit.z,fit.damping,fit.z*fit.damping,fit.z*(.25+fit.damping)};
  },bins);
  const double n = bins.size();
  double z = 0, c = 0, covariance = 0;
  for (const auto &row : result.replicas) {
    z += row[0].real()/n;
    c += row[1].real()/n;
  }
  for (const auto &row : result.replicas)
    covariance += (row[0].real()-z)*(row[1].real()-c)*(n-1)/n;
  std::cout << std::setprecision(16) << result.value[0].real() << ' ' << result.value[1].real()
            << ' ' << result.error[0] << ' ' << result.error[1] << ' ' << covariance << '\n';
  std::cout << "# interaction half-width and error: " << result.value[2].real()
            << ' ' << result.error[2] << '\n';
  std::cout << "# total half-width and error: " << result.value[3].real()
            << ' ' << result.error[3] << '\n';
}
