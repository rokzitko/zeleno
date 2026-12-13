# Getting started

Zeleno calculates and checks Green's functions. Start with the representation closest to your data.
A list of transitions gives a sum over poles. A table of densities gives a continuum. A finite list of Matsubara values gives a truncated Fourier series. Each of these carries different information, even if they describe the same physical system.

Throughout this manual $\hbar=k_{\mathrm B}=1$. Choose one energy unit, for example the half-bandwidth $D$. Then time and inverse temperature are in units of $1/D$. The chemical potential is the origin of energy for thermal integrals. Normalize a canonical fermion spectrum per spin and orbital. Spin summation is explicit.

## How to use this manual

Part I starts with an equilibrium file. In Part II, the [worked calculations](../examples/README.md) give the physics, inputs, programs and reference results. Long tables are excerpted with scripts to regenerate them. Part III derives the methods and discusses numerical accuracy. Part IV is for looking up individual operations. The [operation index](../examples/operations.md) links directly to the programs. Every calculation can be reproduced without downloading solver output.

Run chapter programs from the repository root. Compile C++ as in the first calculation below. For worked examples, change to the directory containing `input.dat` first. The tables give rounded values; use `reference.dat` for numerical comparisons.

- **From transitions to thermodynamics.** Start with [a continuum and two bound states](../examples/mixed-spectrum/). Follow the missing weight into the occupation and compare the [two Fourier directions](../examples/moment-convergence/) with the exact result for a single level.
- **From lattice data to an impurity.** Compare [three local band shapes](../examples/band-shapes/), extract the [hybridization of a dimer](../examples/hybridization/) and decide [which part of an inverse pole belongs to the bath](../examples/pole-separation/). Repeat the inversion with [noncommuting matrices](../examples/matrix-dyson/).
- **From NRG bins to a low-energy scale.** Check [the input mass](../examples/nrg-files/), resolve [an elastic line](../examples/nrg-adaptive/) and compare [two self-energy estimators](../examples/estimator-comparison/) before interpreting a [low-energy fit](../examples/low-energy/).
- **After a quench.** Compare [earlier-time](../examples/quench/) and [center-time](../examples/wigner/) spectra of the same dimer. Then distinguish the effects of [state preparation](../examples/contour/) and [discarding memory](../examples/memory/) on a Dyson solution.

## From an equilibrium spectrum to three representations

Use the [spectral sum rules](../examples/read-spectrum/) input, or save the following rows as `examples/read-spectrum/input.dat` if working from the PDF.

```text
# energy  density
-1 0
0  0.6666666666666666667
2  0
```

The second column is **density per unit energy**. Integrating straight segments gives one state per spin, with one third below zero. Install the Python interface with `python -m pip install .` from the checkout. The C++ version is in the worked calculation.

```python
import numpy as np
import zeleno as z

s = z.read_density("examples/read-spectrum/input.dat")
print(z.format_report(z.diagnose_fermion(s, first_moment=1/3)))
print(s.occupation(0.), s.occupation(1/8))
w = np.linspace(-2,3,501)
gr = s(w)
iw = z.matsubara_grid(64, beta=8)
gi = s(iw)
tau = np.linspace(0,8,257)
gt = s.imaginary_time(tau, beta=8)
np.testing.assert_allclose(-gt[-1], s.occupation(1/8))
```

![Density, dispersive and absorptive parts of the asymmetric band](figures/retarded.png)

The occupation rises from $1/3$ to 0.33761. Check the normalization and sign before interpreting it. `gr` contains the retarded boundary values, `gi` the same analytic function at positive imaginary frequencies and `gt` the imaginary-time correlator. Each result follows its own argument grid. Only `gt` has the occupation as a one-sided endpoint. For a file of positive frequencies rather than a density, follow the [solver round trip](../examples/iw-roundtrip/).

## Two poles and a symmetry test

The half-filled Hubbard atom has two charge excitations. For $U=2$ their energies are $-1$ and $1$, with equal weights. The local Green function is

$$
G(z)=\frac{1/2}{z+1}+\frac{1/2}{z-1}=\frac{z}{z^2-1}.
$$

This C++ program evaluates the first positive Matsubara frequency at $\beta=8$ and the occupation of one spin species.

```cpp
#include <zeleno/zeleno.hpp>
#include <iostream>

int main() {
  const auto atom = zeleno::Spectrum::from_poles({{-1., 0.5}, {1., 0.5}});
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

The real part vanishes by particle-hole symmetry. The imaginary part is approximately $-0.34023$, and the occupation is $1/2$. Which statements survive if the lower line has weight $p=3/4$? Keep both energies fixed and assign $1-p$ to the upper line. This now describes an asymmetric two-level spectrum. At positive $\omega$,

$$
G(i\omega)=\frac{2p-1-i\omega}{1+\omega^2},\qquad
n=p+(1-2p)f(1,T).
$$

The imaginary part stays the same at **every** Matsubara frequency, whereas the occupation rises to $0.7498323$ at $\beta=8$. Retaining only the imaginary column of a solver file would make the two spectra indistinguishable. The real part carries the missing asymmetry.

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

The two interfaces use the same C++ numerical routines. Scalar complex results remain complex even when the answer is real. Pass real coordinates and real or complex samples as one-dimensional sequences. For real arguments the bindings accept Python and NumPy complex numbers only if their imaginary part is zero. Python sequences are normally copied; `TransformPlan.evaluate_into` uses NumPy buffers directly. Matrix routines take NumPy arrays. C++ uses `double`, `std::complex<double>` (also named `zeleno::Complex`) and, for the optional matrix routines, `Eigen::MatrixXcd`.

Check `z.__version__` and `z.build_info` to identify the installed compiler, C++ standard and Eigen support. The installed `_core.pyi` is generated from that particular build. Use `help(z.Spectrum)` or `help(z.self_energy)` for argument names, defaults and physical conventions. Numerical vectors such as `s.density` and `DysonSeries.value` are independent NumPy arrays. Editing a returned array does not update the stored spectrum.

## Conventions at the interface

The reference uses Python argument names. In C++ qualify functions and types with `zeleno::`, use scoped enumerators such as `Statistics::boson` and pass arguments positionally. For a `std::span<const Complex>` a `std::vector<zeleno::Complex>` suffices; a real vector is not implicitly a complex vector. A missing crossing or an exterior integral that is undefined in isolation is `std::nullopt` in C++ and `None` in Python. Check the optional before using its value.

In C++ a `Spectrum` owns its grid, densities and poles. Pass vectors by value to retain a separate copy or use `std::move` to transfer their storage. `s.grid()`, `s.density()` and `s.poles()` give read-only references into the spectrum. In Python the corresponding properties are `s.grid`, `s.density` and `s.poles`. To change a density, construct a new spectrum so that the interpolant is recomputed.

### Units and normalization

Changing the energy unit from eV to meV multiplies pole energies by $10^3$ but leaves orbital pole weights unchanged. The numerical orbital density and inverse temperature are divided by $10^3$ and a bath residue is multiplied by $10^6$. These rescalings leave $n$ and $\beta E$ invariant.

| Input or result | Physical meaning | Units for a canonical orbital |
|---|---|---|
| `Pole.weight` | Area of a spectral line | dimensionless |
| `Spectrum.density` | Weight per energy of the regular part | inverse energy |
| `s(z)` | Resolvent, retarded for positive imaginary part | inverse energy |
| `s.imaginary_time(tau,beta)` | Thermal correlator with the overall minus sign | dimensionless |
| `matsubara(n,beta)` | Real frequency multiplying $i$ | energy |
| `hybridization(...).value` | Complex $\Delta$, including its real part | energy |
| `pole.weight` from `bath_pole` | Integrated mass in the spectrum of $\Delta$ | energy squared |

### A result, an absent result or an error?

Consider the asymmetric two-line spectrum above. The numerator of $G(z)$ is $z-1/2$. Consequently `bath_pole` finds a zero of $G$ at $1/2$ inside $(-1,1)$, but none inside $(-1,0)$. Both intervals are empty of spectral weight. In contrast $(-2,0)$ contains a line and is not a valid gap. The following C++ program distinguishes the three cases.

```cpp
#include <zeleno/bath.hpp>
#include <iostream>
#include <utility>

int main() {
  const zeleno::Spectrum s({}, {}, {{-1., .75}, {1., .25}});
  for (auto [lo, hi] : {std::pair{-1., 1.}, std::pair{-1., 0.}, std::pair{-2., 0.}}) {
    try {
      const auto pole = zeleno::bath_pole(s, lo, hi);
      if (pole) std::cout << pole->energy << ' ' << pole->weight.real() << '\n';
      else std::cout << "no zero in the gap\n";
    } catch (const std::invalid_argument &error) {
      std::cout << error.what() << '\n';
    }
  }
}
```

The first line gives `0.5 0.75`, the second reports no zero and the third identifies the invalid interval. The residue $0.75$ is the squared hopping of the [asymmetric dimer](../examples/hybridization/). The same two spectral lines interpreted as an interacting impurity need independent self-energy information before this residue can be assigned to an external orbital.

## Choosing a representation

- For unbroadened poles, evaluate `Spectrum` directly at complex frequencies. Do this before broadening if you need occupations or moments.
- For a continuum, supply its energy grid and density. Check what happens as you refine the grid and extend the support.
- For a signed imaginary part, use `kramers_kronig`. Supply any known constant at infinity separately.
- For a time trace, distinguish a stationary imaginary-time function from a retarded function of two real times. Their transforms and constraints differ.
- For noisy data, keep paired independent bins until the observable has been evaluated. Errors of ratios can depend strongly on correlations.

Continue with the [Essentials](../examples/README.md) for the calculation closest to your data.
