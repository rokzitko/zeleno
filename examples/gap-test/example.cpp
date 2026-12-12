#include <zeleno/analysis.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  std::vector<double> x, hard, soft;
  for (double e, a, b; input >> e >> a >> b;) {
    x.push_back(e);
    hard.push_back(a);
    soft.push_back(b);
  }
  if (!input.eof() || x.empty()) return 1;
  std::cout << "# integrated distance: " << zeleno::spectral_distance(x,hard,soft) << '\n';
  for (double level : {.2,.05,0.}) {
    const auto a = zeleno::suppression(x,hard,level);
    const auto b = zeleno::suppression(x,soft,level);
    if (!a.left || !a.right || !b.left || !b.right) return 1;
    std::cout << std::setprecision(16) << level << ' ' << *a.left << ' ' << *a.right
              << ' ' << *b.left << ' ' << *b.right << '\n';
  }
}
