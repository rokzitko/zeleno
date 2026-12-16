#include <zeleno/bath.hpp>
#include <zeleno/conventions.hpp>
#include <zeleno/spectrum_io.hpp>
#include <iostream>

int main() {
  std::vector<zeleno::Band> bands;
  for (auto [a,b,y] : zeleno::read_table<double,double,double>("input.dat"))
    bands.push_back({{a,b},{y,y}});
  const zeleno::Spectrum s = zeleno::Spectrum::from_bands(bands);
  std::stringstream file;
  const zeleno::Conventions c({{"unit","eV"},{"quantity","density"},{"spin","per_spin"}});
  zeleno::write_spectrum(file,s,c.labels());
  zeleno::SpectrumMetadata labels;
  const zeleno::Spectrum t = zeleno::read_spectrum(file,&labels);
  c.require_compatible(zeleno::Conventions(labels));
  if (labels.at("unit") != "eV" || t.support() != s.continuum_support()) return 1;
  const auto [lo,hi] = s.gaps().at(0);
  const double v = 1.;
  const auto p = zeleno::bound_states(0.,v*v*t,lo,hi).at(0);
  std::cout << std::setprecision(16) << lo << ' ' << hi << ' ' << s.moment(0).real()
            << ' ' << s.occupation(0).real() << ' ' << t(.5).real() << ' '
            << p.energy << ' ' << p.weight.real() << '\n';
}
