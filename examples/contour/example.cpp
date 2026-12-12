#include <zeleno/contour.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

zeleno::Contour zero_level(const std::vector<double> &t, const std::vector<double> &tau,
                          double v, double initial) {
  using zeleno::Complex;
  const auto n = t.size(), m = tau.size();
  const Complex real(0,.5*v*v), mixed(0,.5*v*initial), jump(0,.5*initial*initial);
  const zeleno::TimeTable lesser(n,std::vector<Complex>(n,real));
  const zeleno::TimeTable greater(n,std::vector<Complex>(n,-real));
  const zeleno::TimeTable right(n,std::vector<Complex>(m,mixed));
  const zeleno::TimeTable left(m,std::vector<Complex>(n,-mixed));
  zeleno::TimeTable vertical(m);
  for (size_t i = 0; i < m; ++i)
    for (size_t j = 0; j < m; ++j) vertical[i].push_back(i >= j ? -jump : jump);
  zeleno::ImaginaryBranch b{tau,right,left,vertical,std::vector<Complex>(m,jump)};
  return zeleno::Contour(zeleno::Keldysh(t,lesser,greater),b);
}

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  size_t n;
  for (double ui, uf, beta, end; input >> ui >> uf >> beta >> end >> n;) {
    if (!n) return 1;
    std::vector<double> t, tau;
    for (size_t j = 0; j <= n; ++j) {
      t.push_back(end*j/n);
      tau.push_back(beta*j/n);
    }
    const auto g = zero_level(t,tau,1.,1.);
    const auto sigma = zero_level(t,tau,uf/2,ui/2);
    const auto full = zeleno::contour_dyson(g,sigma);
    const auto free = zeleno::contour_dyson(zeleno::Contour(g.real()),zeleno::Contour(sigma.real()));
    const auto f = zeleno::fermi(ui/2,1/beta);
    const auto a = std::polar(1.,-.5*uf*end);
    const auto exact = zeleno::Complex(0,.5)*(f*a+(1-f)*std::conj(a));
    const auto less = zeleno::Component::lesser;
    std::cout << std::setprecision(16) << n << ' ' << std::abs(full.real()(less,n,0)-exact)
              << ' ' << std::abs(free.real()(less,n,0)-exact) << '\n';
  }
  return !input.eof();
}
