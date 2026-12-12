#include <zeleno/matrix_reconstruction.hpp>
#include <zeleno/table.hpp>
#include <iomanip>
#include <iostream>

int main() {
  using zeleno::Matrix;
  const auto rows = zeleno::read_table<double,double,double>("input.dat");
  if (rows.size() != 1) return 1;
  const auto [xi,gap,noise] = rows[0];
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
