#include <zeleno/contour.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

zeleno::TwoTime retarded(const zeleno::Keldysh &data) {
  const auto &t = data.times();
  zeleno::TimeTable columns(t.size());
  for (size_t j = 0; j < t.size(); ++j)
    for (size_t i = j; i < t.size(); ++i)
      columns[j].push_back(data(zeleno::Component::retarded,i,j));
  return {t,columns};
}

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  size_t n;
  for (double end, cutoff; input >> end >> cutoff >> n;) {
    if (!n) return 1;
    std::vector<double> t;
    for (size_t i = 0; i <= n; ++i) t.push_back(end*i/n);
    const zeleno::TimeTable lesser(n+1,std::vector<zeleno::Complex>(n+1,{0,.5}));
    const zeleno::TimeTable greater(n+1,std::vector<zeleno::Complex>(n+1,{0,-.5}));
    const zeleno::Contour g(zeleno::Keldysh(t,lesser,greater));
    const auto &sigma = g;
    const auto k = zeleno::langreth(g,sigma);
    const zeleno::TwoTime r = zeleno::volterra(retarded(g.real()),retarded(k.real()));
    const auto full = zeleno::contour_dyson(g,sigma);
    const auto reduced = zeleno::contour_dyson(g,zeleno::truncate_memory(sigma,cutoff));
    const auto drift = zeleno::diagnose_memory(full,reduced,.01);
    std::vector<zeleno::Complex> column;
    for (size_t i = 0; i <= n; ++i) column.push_back(r(i,0));
    const auto area = zeleno::fourier(t,column,0.);
    if (std::abs(r.transform(0,0.)-area) > 1e-13) return 1;
    if (std::abs(r.wigner_trace(end/2).transform(0.)-area) > 1e-13) return 1;
    if (std::abs(r(n,0)-full.real()(zeleno::Component::retarded,n,0)) > 1e-13) return 1;
    const auto exact = zeleno::Complex(0,-std::cos(end));
    std::cout << std::setprecision(16) << n << ' ' << std::abs(r(n,0)-exact) << ' '
              << *drift[0].value << ' ' << -area.imag() << '\n';
  }
  return !input.eof();
}
