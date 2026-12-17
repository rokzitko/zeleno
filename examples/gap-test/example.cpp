#include <zeleno/analysis.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> x, hard, soft;
  for (const auto &[e,a,b] : zeleno::read_table<double,double,double>("input.dat")) {
    x.push_back(e);
    hard.push_back(a);
    soft.push_back(b);
  }
  std::cout << "# integrated distance: " << zeleno::spectral_distance(x,hard,soft) << '\n';
  std::vector<double> change;
  for (size_t i = 0; i < x.size(); ++i) change.push_back(hard[i]-soft[i]);
  std::cout << "# weight lost near zero: " << zeleno::negative_weight(x,change) << '\n';
  for (double level : {.2,.05,0.}) {
    const auto a = zeleno::suppression(x,hard,level);
    const auto b = zeleno::suppression(x,soft,level);
    if (!a.left || !a.right || !b.left || !b.right) return 1;
    std::cout << std::setprecision(16) << level << ' ' << *a.left << ' ' << *a.right
              << ' ' << *b.left << ' ' << *b.right << '\n';
  }
}
