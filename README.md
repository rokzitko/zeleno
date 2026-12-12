# Zeleno

**Green's functions for quantum many-body physics** · C++20 and Python

[User's and Reference Manual (PDF)](https://raw.githubusercontent.com/rokzitko/zeleno/main/docs/zeleno.pdf) ·
[Worked examples](examples/README.md) · [Operation index](examples/operations.md) · [Getting started](docs/index.md) ·
[Numerical conventions](docs/spectra.md) · [Tests](CONTRIBUTING.md)

Zeleno evaluates Green's functions from discrete poles and continuous spectra, performs dispersion and Fourier transforms, and tests physical constraints. The C++ core needs only standard headers. No many-body solver is required.

```cpp
#include <zeleno/spectrum.hpp>
#include <iostream>

int main() {
  zeleno::Spectrum atom({}, {}, {{-1., 0.5}, {1., 0.5}});
  std::cout << atom.occupation(0.) << '\n';  // (0.5,0), per spin
}
```

Save as `atom.cpp`, then run `c++ -std=c++20 -Iinclude atom.cpp -o atom` and `./atom`.
For Python, install with `python -m pip install .` from this checkout:

```python
import zeleno as z

atom = z.Spectrum(poles=[z.Pole(-1, 0.5), z.Pole(1, 0.5)])
print(atom(1j*z.matsubara(0, beta=8)))
print(z.format_report(z.diagnose_fermion(
    atom, first_moment=0, temperature=0, measured_occupation=0.5)))
```

## What can I calculate?

The [37 worked calculations](examples/README.md) include programs, input tables, derivations and numerical results. All have a Python version and all except TRIQS exchange have a standalone C++ version. The [operation index](examples/operations.md) lists the calls by language.

| Question | Starting point |
|---|---|
| How much weight lies below the Fermi level? | [Bound states and continuum](examples/mixed-spectrum/) |
| Can the imaginary axis distinguish two band shapes? | [Analytic bands](examples/band-shapes/) and [gap thresholds](examples/gap-test/) |
| How do I reconstruct a retarded function on an irregular grid? | [Hilbert and Kramers–Kronig transforms](docs/spectra.md) |
| Can I restore positivity and preserve known moments? | [Weighted spectral fit](examples/reconstruction/) and [Nambu partners](examples/matrix-nambu/) |
| How do I reuse a transform across DMFT iterations? | [Batched propagators](examples/batch/) and [benchmarks](CONTRIBUTING.md#performance) |
| How much do unmeasured spectral tails contribute? | [Inverse-square tails](examples/spectral-tail/) |
| How do I avoid losing the first energy-weighted transform to roundoff? | [Cubic interpolation and moments](examples/weighted-band/) |
| How do I reconstruct a matrix self-energy or DMFT bath? | [Auxiliary level](examples/matrix-dyson/) and [Dyson equations](docs/dyson.md) |
| Can missing tails mimic orbital coherence? | [Matrix occupations and midpoint functions](examples/matrix-thermal/) |
| Does clipping hide a noncausal self-energy? | [Estimator comparison](examples/estimator-comparison/) |
| Does every zero of an impurity propagator imply a bath pole? | [Pole separation](examples/pole-separation/) |
| Does a gap in the DOS give a pole in the hybridization? | [Gapped bands](examples/gapped-bands/) and [pole uncertainties](examples/bath-pole/) |
| Can two bath orbitals give a single matrix pole? | [Degenerate bath levels](examples/matrix-poles/) |
| Can the bath and the impurity both have a pole at zero? | [Coincident pole and zero](examples/matrix-coincidence/) |
| How do I average NRG twists and broaden elastic and inelastic lines? | [NRG broadening](docs/nrg.md) |
| Does my frequency mesh resolve the thermal kernel? | [Thermal convolution](examples/thermal-mesh/) |
| How do moments affect the imaginary-time discontinuity? | [Hubbard atom](examples/hubbard-atom/) and [cutoff convergence](examples/moment-convergence/) |
| What distinguishes a band-edge singularity from a static fluctuation? | [Thermal kernels](examples/thermal-edge/) |
| How do initial correlations enter the Dyson equation? | [Contour convolution](docs/contour.md) and [interaction quench](examples/contour/) |
| Is negative spectral weight after a quench unphysical? | [Two-time functions](docs/time.md) |
| Is the distribution consistent with the energy reference? | [Fluctuation–dissipation test](examples/fluctuation/) |
| What does a memory cutoff change? | [Coherent bath](examples/memory/) |
| Does a transient spectrum depend on the observation window? | [Wigner transform after an interacting quench](examples/wigner/) |
| Is my estimate of $Z$ stable? | [Low-energy fits](examples/low-energy/) |
| How do measurement errors propagate to $Z$ and damping? | [Paired Dyson inversion and fitting](examples/fit-errors/) |
| How sensitive is a transform to binning or broadening? | [Resolution checks](examples/resolution/) |
| Are the off-diagonal elements compatible with causality? | [Matrix example](examples/matrix/) |
| How do I use existing numerical results? | [NRG files](examples/nrg-files/) and [TRIQS archives](examples/triqs/) |

![Transient spectral function of a two-site system](docs/quench.png)

**A quench in a two-site system.** The negative region at fixed earlier time is physical.
Both curves have unit integrated weight. The [exact calculation](examples/quench/) uses $U=4J$ and the plot uses $\eta=0.1J$.

## Installation

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --install build
```

Use `find_package(zeleno 0.1.0 EXACT CONFIG REQUIRED)` and `target_link_libraries(my_solver PRIVATE zeleno::zeleno)`.
For the optional matrix and moment-fitting routines, install Eigen 3.4 or newer, add `-DZELENO_WITH_EIGEN=ON` to CMake, or run
`python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`.
See [installation and version selection](docs/index.md) for CMake components.

## Status

The initial 0.1 series is under development. The [coverage inventory](ROADMAP.md) distinguishes available calculations from planned extensions.
The [diagnostic guide](docs/diagnostics.md) describes the assumptions behind each check.

Licensed under [GPL-3.0-or-later](LICENSE).
