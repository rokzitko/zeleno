#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<std::vector<zeleno::Pole>> runs(4);
  for (auto [j,e,m] : zeleno::read_table<size_t,double,double>("input.dat"))
    runs.at(j).push_back({e,m});
  const auto p = zeleno::z_average(runs);
  const auto raw = zeleno::Spectrum::from_poles(p);
  for (auto f : zeleno::diagnose_fermion(raw))
    if (f.status != zeleno::Status::pass) return 1;
  std::vector<double> w;
  for (int j = -512; j <= 512; ++j) w.push_back(j/256.);
  const auto first = zeleno::nrg_broaden(runs[0],w,.25,.02,zeleno::Crossover::peak);
  const auto avg = zeleno::nrg_broaden(p,w,.25,.02,zeleno::Crossover::peak);
  const zeleno::Spectrum s(w,avg);
  const double n = raw.occupation(.05).real(), smooth = s.occupation(.05).real();
  std::cout << "# broadened mass " << s.moment(0).real() << '\n';
  for (size_t j = 0; j < w.size(); ++j)
    std::cout << std::setprecision(16) << w[j] << ' ' << first[j].real() << ' '
              << avg[j].real() << ' ' << n << ' ' << smooth << '\n';
}
