#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  const auto rows = zeleno::read_table<double,double>("input.dat");
  if (rows.size() != 1) return 1;
  const auto [e,gamma] = rows[0];
  if (gamma <= 0.) return 1;
  const auto level = zeleno::Spectrum::from_poles({{e,1.}});
  const double n = .5-std::atan(e/gamma)/zeleno::pi;
  const auto test = zeleno::check_friedel(level({0.,gamma}),gamma,n,0.,true,true);
  if (test.status != zeleno::Status::pass) return 1;
  std::vector<double> w, a;
  for (int j = -256; j <= 256; ++j) {
    w.push_back(j/128.);
    const auto g = level({w.back(),gamma});
    a.push_back(-g.imag()/zeleno::pi);
    std::cout << std::setprecision(16) << w.back() << ' ' << a.back() << ' '
              << g.real() << ' ' << g.imag() << '\n';
  }
  std::cout << "# occupied inside window " << zeleno::Spectrum(w,a).occupation(0.).real() << '\n';
  for (auto &x : w) x -= e;
  const auto peak = zeleno::central_peak(w,a);
  if (!peak.left || !peak.right) return 1;
  std::cout << "# FWHM " << *peak.right-*peak.left << '\n';
}
