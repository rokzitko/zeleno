#include <zeleno/matrix_gf.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  Matrix h(2,2), t(2,2), p(2,2);
  h << .25,.1,.1,-.25;
  t << .5,0.,0.,-.25;
  p << .25,0.,0.,0.;
  const auto z = zeleno::MatrixGF::frequency(2);
  const zeleno::MatrixGF Sigma(zeleno::MatrixSpectrum({}, {}, {{0.,p}}));
  const auto q = z-h-Sigma;
  const zeleno::MatrixGF G = ((q-t).inverse()+(q+t).inverse())/2.;
  const auto G0 = (G.inverse()+Sigma).inverse();
  const zeleno::MatrixGF Delta = z-h-G0.inverse();
  const auto tail = Delta.high_frequency(1);
  if ((tail[2]-t*t).norm() > 1e-13) return 1;
  const auto poles = G.decompose();
  for (auto [w] : zeleno::read_table<double>("input.dat")) {
    const zeleno::Complex iw(0,w);
    const auto d = Delta(iw);
    if ((G(iw)-poles(iw)).norm() > 1e-13) return 1;
    std::cout << std::setprecision(16) << w << ' ' << G(iw)(0,0).imag() << ' '
              << d(0,1).real() << ' ' << d(0,1).imag() << ' ' << G0(iw)(0,0).imag() << '\n';
  }
}
