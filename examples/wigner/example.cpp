#include <zeleno/contour.hpp>
#include <zeleno/diagnostics.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  size_t n;
  for (double u, center, w, shorter; input >> u >> center >> w >> shorter >> n;) {
    if (!n || n%2) return 1;
    std::vector<double> t;
    for (size_t i = 0; i <= n; ++i) t.push_back(2*center*i/n);
    zeleno::TimeTable lesser(n+1), greater(n+1);
    const zeleno::Complex I(0,1);
    for (size_t i = 0; i <= n; ++i) {
      for (double y : t) {
        const double x = t[i];
        lesser[i].push_back(I*std::cos(x)*std::cos(y));
        greater[i].push_back(-I*std::exp(-I*u*(x-y))*std::sin(x)*std::sin(y));
      }
    }
    const zeleno::Keldysh data(t,lesser,greater);
    const double occ = std::pow(std::cos(center),2);
    std::cout << "# occupation at center: " << data.occupation(n/2).real() << '\n';
    for (const auto &f : zeleno::diagnose_equal_time(data,n/2,1e-8,occ))
      if (f.status != zeleno::Status::pass) return 1;
    const zeleno::RelativeTime trace = data.wigner_trace(zeleno::Component::retarded,center);
    const auto r = trace.transform(w);
    const auto report = zeleno::diagnose_window(trace,std::vector{w},shorter,.01);
    std::cout << std::setprecision(16) << n << ' ' << r.real() << ' ' << r.imag()
              << ' ' << *report[0].value << '\n';
    std::cout << "# shorter Hann: " << trace.truncated(shorter).transform(w,zeleno::TimeWindow::hann) << '\n';
  }
  return !input.eof();
}
