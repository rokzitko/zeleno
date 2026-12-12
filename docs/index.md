# Getting started

Zeleno calculates and checks Green's functions. Start with the representation closest to your data.
A list of transitions gives a sum over poles. A table of densities gives a continuum. A finite list of Matsubara values gives a truncated Fourier series. Each of these carries different information, even if they describe the same physical system.

Throughout this manual $\hbar=k_{\mathrm B}=1$. Choose one energy unit, for example the half-bandwidth $D$. Then time and inverse temperature are in units of $1/D$. The chemical potential is the origin of energy for thermal integrals. Normalize a canonical fermion spectrum per spin and orbital. Spin summation is explicit.

## A first calculation

The half-filled Hubbard atom has two charge excitations. For $U=2$ their energies are $-1$ and $1$, with equal weights. The local Green function is

$$
G(z)=\frac{1/2}{z+1}+\frac{1/2}{z-1}=\frac{z}{z^2-1}.
$$

This C++ program evaluates the first positive Matsubara frequency at $\beta=8$ and the occupation of one spin species.

```cpp
#include <zeleno/zeleno.hpp>
#include <iostream>

int main() {
  zeleno::Spectrum atom({}, {}, {{-1., 0.5}, {1., 0.5}});
  double beta = 8.;
  double w = zeleno::matsubara(0, beta);
  std::cout << atom({0., w}) << '\n';
  std::cout << atom.occupation(1/beta) << '\n';
}
```

In the project root save this as `atom.cpp`. Compile and run:

```sh
c++ -std=c++20 -Iinclude atom.cpp -o atom
./atom
```

The real part vanishes by particle-hole symmetry. The imaginary part is approximately $-0.34023$, and the occupation is $1/2$. Try unequal weights: which of these statements survives?

## Installation and version selection

For use from more than one project install the headers and CMake configuration. CMake 3.25 or newer is required for this step.

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --install build
```

In the calling program use:

```cmake
find_package(zeleno 0.1.0 EXACT CONFIG REQUIRED)
target_link_libraries(my_solver PRIVATE zeleno::zeleno)
```

Pass `-DCMAKE_PREFIX_PATH="$HOME/.local"` when configuring that program. CMake supplies the header location and C++ standard; the basic target adds no binary library.
For matrix operations install Eigen 3.4 or newer, add `-DZELENO_WITH_EIGEN=ON` when configuring Zeleno, then use:

```cmake
find_package(zeleno 0.1.0 EXACT CONFIG REQUIRED COMPONENTS matrix)
target_link_libraries(my_solver PRIVATE zeleno::matrix)
```

Include `<zeleno/matrix.hpp>` for matrix operations, `<zeleno/matrix_spectrum.hpp>` for matrix spectral measures or `<zeleno/matrix_reconstruction.hpp>` for constrained matrix fits. All routines without Eigen are accessible with `<zeleno/zeleno.hpp>`.

## Python

Use Python 3.10 or later and a C++20 compiler. From the checkout, `python -m pip install .` builds the bindings and installs NumPy if needed. For the Eigen routines install instead with `python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`. Use a fresh virtual environment for each configuration.

```python
import zeleno as z

atom = z.Spectrum(poles=[z.Pole(-1, 0.5), z.Pole(1, 0.5)])
print(atom(1j*z.matsubara(0, 8)))
print(z.format_report(z.diagnose_fermion(
    atom, first_moment=0, temperature=0.125, measured_occupation=0.5)))
```

The two interfaces use the same C++ numerical routines. Scalar complex results remain complex even when the answer is real. Pass real coordinates and real or complex samples as one-dimensional sequences. Python sequences are normally copied; `TransformPlan.evaluate_into` uses NumPy buffers directly. Matrix routines take NumPy arrays. C++ uses `double`, `std::complex<double>` (also named `zeleno::Complex`) and, for the optional matrix routines, `Eigen::MatrixXcd`.

## Choosing a representation

- For unbroadened poles, evaluate `Spectrum` directly at complex frequencies. Do this before broadening if you need occupations or moments.
- For a continuum, supply its energy grid and density. Check what happens as you refine the grid and extend the support.
- For a signed imaginary part, use `kramers_kronig`. Supply any known constant at infinity separately.
- For a time trace, distinguish a stationary imaginary-time function from a retarded function of two real times. Their transforms and constraints differ.
- For noisy data, keep paired independent bins until the observable has been evaluated. Errors of ratios can depend strongly on correlations.

The following chapters specify the routines and the assumptions behind them. The offline manual concludes with complete runnable examples and their reference results.
