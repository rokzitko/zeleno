#include <zeleno/spectrum.hpp>
int main() {
  zeleno::Spectrum atom({}, {}, {{0.,1.}});
  return atom.occupation(0.) == 0.5 ? 0 : 1;
}
