# Zeleno

**Green's functions for quantum many-body physics** · C++20 and Python

[Download the manual (PDF)](https://raw.githubusercontent.com/rokzitko/zeleno/main/docs/zeleno.pdf) ·
[Getting started](docs/index.md) · [Worked examples](examples/README.md) ·
[API reference](docs/api.md) · [Operation index](examples/operations.md) · [Tests](CONTRIBUTING.md)

Zeleno computes Green's functions and physical observables from spectra, solver tables and time traces. Its header-only C++ core uses the standard library. The Python interface uses the same numerical routines. No solver is required.

![Spectral density and both components of the retarded Green's function](docs/figures/retarded.png)

**An asymmetric band.** The spectral density fixes the imaginary part, $\mathrm{Im}\thinspace G^R=-\pi A$. The real part depends on the entire band and extends beyond it. [Calculate this curve](examples/retarded/) or [test a finite frequency cutoff](examples/kk-grid/).

## From a file to observables

From the checkout, run `python -m pip install .`. The [input file](examples/read-spectrum/input.dat) gives energy relative to the chemical potential and spectral density per spin.

```python
import zeleno as z

s = z.read_density("examples/read-spectrum/input.dat")
print(z.format_report(z.diagnose_fermion(s, first_moment=1/3)))
print(s.occupation(0.125).real)  # 0.3376135223
print(s(0.))                    # -0.46209812 - 2.09439510j
g = s(z.matsubara_grid(64, beta=8))
```

In C++ save the following as `band.cpp` and run `c++ -std=c++20 -Iinclude band.cpp -o band` followed by `./band`. No library needs linking.

```cpp
#include <zeleno/zeleno.hpp>
#include <iostream>

int main() {
  std::vector<double> e, a;
  for (auto [x,y] : zeleno::read_table<double,double>("examples/read-spectrum/input.dat")) {
    e.push_back(x);
    a.push_back(y);
  }
  const zeleno::Spectrum s(e,a);
  std::cout << s.occupation(.125).real() << ' ' << s(0.) << '\n';
  const auto g = s(zeleno::matsubara_grid(64,8.));
}
```

## What can I calculate?

| Start with | Calculate |
|---|---|
| An equilibrium density | [Sum rules and occupation](examples/read-spectrum/), [Matsubara values](examples/density-iw/), [imaginary time](examples/density-tau/) |
| Transition energies and weights | [Broadening](examples/broaden-lines/), [NRG twist averaging](examples/nrg-observables/), [thermal convolution](examples/thermal-mesh/) |
| A solver table | [Sampled functions](examples/sampled/), [Fourier round trip](examples/iw-roundtrip/), [self-energy extraction](examples/dyson-grid/), [quasiparticle weight](examples/measured-sigma/) |
| A lattice or impurity model | [Resonant level](examples/resonant-level/), [DMFT update](examples/bethe-step/), [coupled orbitals](examples/matrix-orbitals/), [Nambu symmetry](examples/matrix-nambu/) |
| Correlations and uncertainties | [Bose zero mode](examples/oscillator/), [two-time dynamics](examples/wigner/), [paired error propagation](examples/fit-errors/) |

The [calculation index](examples/README.md) also covers TRIQS exchange, constrained reconstruction, bath poles and contour Dyson equations. Each calculation includes input data, physical conventions, runnable programs and numerical results.

## Installation and status

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --install build
```

Use `find_package(zeleno 0.1.0 EXACT CONFIG REQUIRED)` and `target_link_libraries(my_solver PRIVATE zeleno::zeleno)`.
For matrix operations and moment fits install Eigen 3.4 or newer and add `-DZELENO_WITH_EIGEN=ON` to CMake, or run `python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`.
See [installation and version selection](docs/index.md) for CMake components.

The initial 0.1 series is under development. See the [coverage inventory](ROADMAP.md) and [diagnostic guide](docs/diagnostics.md).
Licensed under [GPL-3.0-or-later](LICENSE).
