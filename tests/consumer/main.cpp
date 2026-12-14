#include <zeleno/gf.hpp>
int main() {
  zeleno::Spectrum atom({}, {}, {{0.,1.}});
  const zeleno::GF g(atom);
  const auto weiss = (g.inverse()+.5).inverse();
  return atom.occupation(0.) == 0.5 && weiss(.5) == 1. ? 0 : 1;
}
