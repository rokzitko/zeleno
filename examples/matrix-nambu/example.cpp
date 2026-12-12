#include <zeleno/matrix_reconstruction.hpp>
#include <fstream>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  std::ifstream input("input.dat");
  input.ignore(200, '\n');
  double xi, gap, noise;
  if (!(input >> xi >> gap >> noise)) return 1;
  const double e = std::hypot(xi,gap);
  const Matrix unit = Matrix::Identity(4,4);
  Matrix h(4,4);
  h << xi,0.,0.,gap,  0.,xi,-gap,0.,  0.,-gap,-xi,0.,  gap,0.,0.,-xi;
  const Matrix p = (unit+h/e)/2.;
  const zeleno::MatrixSpectrum raw({}, {}, {{-e,unit-p-noise*p},{e,1.04*p}});
  const auto fit = zeleno::reconstruct_matrix_spectrum(raw,std::vector{unit},{},true,1e-14);
  for (const auto &[energy,w] : fit.spectrum.poles())
    std::cout << std::setprecision(16) << energy << ' ' << w(0,0).real() << ' '
              << w(2,2).real() << ' ' << w(0,3).real() << '\n';
  auto rotated = zeleno::nambu_rotate(fit.spectrum.poles()[1].weight,zeleno::pi/2);
  std::cout << "# rotated anomalous weight: " << rotated(0,3) << '\n';
}
