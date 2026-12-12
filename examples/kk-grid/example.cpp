#include <zeleno/zeleno.hpp>
#include <iomanip>
#include <iostream>

int main() {
  std::vector<double> x, y, w, inner;
  for (auto [e,v] : zeleno::read_table<double,double>("input.dat")) {
    x.push_back(e);
    y.push_back(v);
    if (std::abs(e) <= 1) {
      w.push_back(e);
      inner.push_back(v);
    }
  }
  const auto small = zeleno::kramers_kronig(w,inner,w,0.,zeleno::Interpolation::linear,
                                          zeleno::KKEndpoint::subtracted);
  const auto wide = zeleno::kramers_kronig(x,y,w);
  for (size_t j = 0; j < w.size(); ++j) {
    const double r = (1./zeleno::Complex(w[j]-.25,.5)).real();
    std::cout << std::setprecision(16) << w[j] << ' ' << small[j] << ' ' << wide[j]
              << ' ' << small[j]-r << ' ' << wide[j]-r << '\n';
  }
}
