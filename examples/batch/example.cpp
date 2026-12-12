#include <zeleno/batch.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> x;
  std::vector<zeleno::Complex> density, freq;
  for (int j = -128; j <= 128; ++j) {
    const double e = j/128.;
    x.push_back(e);
    density.push_back(.75*(1.-e*e));
  }
  zeleno::Spectrum dos(x,density,{},zeleno::Interpolation::steffen);
  zeleno::TransformPlan plan(dos);
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  for (double w, eta; input >> w >> eta;) freq.emplace_back(w,eta);
  if (!input.eof() || freq.empty()) return 1;
  std::vector<zeleno::Complex> out(freq.size());
  plan.evaluate_into(freq,out,2);
  if (out != plan.evaluate(freq)) return 1;
  if (std::abs(plan({0.,1.})-dos({0.,1.})) > 1e-13) return 1;
  // The KK input is Im G, not the positive DOS.
  for (auto &a : density) a *= -zeleno::pi;
  zeleno::TransformPlan kk(zeleno::Spectrum(x,density,{},dos.interpolation()));
  std::vector<double> real_axis;
  for (auto z : freq) if (z.imag() == 0.) real_axis.push_back(z.real());
  const auto dispersive = kk.kk(real_axis);
  size_t k = 0;
  for (size_t j = 0; j < freq.size(); ++j)
    if (freq[j].imag() == 0. && std::abs(dispersive[k++]-out[j].real()) > 1e-13) return 1;
  for (size_t j = 0; j < freq.size(); ++j)
    std::cout << std::setprecision(16) << freq[j].real() << ' ' << freq[j].imag()
              << ' ' << out[j].real() << ' ' << out[j].imag() << '\n';
}
