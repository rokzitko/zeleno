#include <zeleno/nrg.hpp>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<zeleno::Pole> poles;
  zeleno::AdaptiveRun run{1.,2.,.1,1.,"local",false,{},0.};
  for (double e, w, s; input >> e >> w >> s;) {
    poles.push_back({e,w});
    if (e == 0.) run.elastic += w;
    else run.bins.push_back({e,s,w});
  }
  if (!input.eof() || poles.empty()) return 1;
  run.validate();
  auto mass = run.elastic;
  for (const auto &line : run.bins) mass += line.weight;

  // Create a private directory so an existing solver file is never overwritten.
  namespace fs = std::filesystem;
  const auto id = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto folder = fs::temp_directory_path()/("zeleno-bins-"+std::to_string(id));
  if (!fs::create_directory(folder)) return 1;
  const auto path = folder/"spec.bin";
  std::ofstream out(path,std::ios::binary);
  double written = 0;
  for (const auto &p : poles) {
    const double record[]{p.energy,p.weight.real()};
    out.write(reinterpret_cast<const char *>(record),sizeof record);
    written += record[1];
  }
  out.close();
  if (!out) return 1;
  const std::vector<double> x{-1.,0.,1.};
  const auto y = zeleno::nrg_broaden_file(path.string(),x,.4,.1,zeleno::Crossover::peak,0.,false,1,2);
  fs::remove(path);
  fs::remove(folder);
  const zeleno::Spectrum s({}, {}, poles);
  std::cout << std::setprecision(16) << written << ' ' << s.moment(0).real() << ' '
            << mass.real() << ' ' << s.moment(1).real() << ' ' << y[1].real() << '\n';
}
