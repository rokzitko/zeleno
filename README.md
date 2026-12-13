# Zeleno

**Green's functions for quantum many-body physics** · C++20 and Python

[Download the manual (PDF)](https://raw.githubusercontent.com/rokzitko/zeleno/main/docs/zeleno.pdf) ·
[Getting started](docs/index.md) · [Worked examples](examples/README.md) ·
[API reference](docs/api.md) · [Operation index](examples/operations.md) · [Tests](CONTRIBUTING.md)

Zeleno puts **exact poles, disconnected bands, algebraic thresholds and logarithmic van Hove singularities in one spectral measure**. Give each band its own grid and tabulate only the finite prefactor. The same scalar or matrix spectrum determines retarded and Matsubara Green's functions, imaginary-time correlations, occupations and sum rules.

The [Lieb lattice](examples/lieb-flat/) combines two logarithmic saddles with a flat band of weight $1/3$. The [square lattice](examples/square-bath/) has a divergent DOS but vanishing impurity bath damping at half filling. In a gap, Zeleno finds [bound-state energies and residues](examples/hard-gap/) from the Dyson equation.

![Spectral maps: poles detach from a reservoir, magnetic impurity levels cross at zero, and an insulating gap opens](docs/figures/spectral-map.png)

**Left to right:** in the [resonant-level model](examples/bound-level/) two bound states detach from the band for $g>1$, [Yu–Shiba–Rusinov states](examples/shiba/) cross at $\alpha=1$, and the [ionic chain](examples/ionic-chain/) develops a gap $2m$. Color shows $-\mathrm{Im}\thinspace G(\omega+i\eta)/\pi$ on a logarithmic scale with $\eta=0.0125$ in each model's units. The width is for display only.

## Find a bound state in a gap

Take a [two-band semiconductor](examples/hard-gap/) with half its weight in each band. Couple a level at zero to the host with $V=1$ eV. From the checkout, install with `python -m pip install .` and run:

```python
import zeleno as z

host = z.Spectrum.from_bands([
    z.Band([-2, -1], [0.5, 0.5]),
    z.Band([ 1,  2], [0.5, 0.5]),
])
lo, hi = host.gaps()[0]                     # (-1, 1) eV
V = 1.0
state, = z.bound_states(0, V**2 * host, lo, hi)
print(state.energy, state.weight.real)       # 0.0  0.6666666666666666
```

The host density vanishes at zero, yet the impurity has a pole there carrying **two thirds** of its spectral weight. Joining the four endpoints on a single grid would fill the gap. The [manual](docs/index.md) shows how to combine a local continuum and its poles, with examples in C++ and Python.

## Van Hove singularity or flat band?

![Chain, square and Lieb lattices with their dispersions and densities of states at two resolutions](docs/figures/lattice-dos.png)

Reduce the Lorentzian width by a factor of four. The chain edge nearly doubles in height, the square-lattice saddle grows logarithmically, and the Lieb flat-band peak would quadruple. The arrow shows its exact weight $1/3$ per site and spin, separately from the dispersive bands. [Compare the three lattices](examples/lattice-dos/) at matched bandwidth.

For a simple model of a saddle, take $\rho(E)=\tfrac12\log(1/|E|)$ on $[-1,1]$. Put the logarithm on the two edges facing zero:

```python
import zeleno as z

right = z.Spectrum.from_bands([z.Band([0, 1], [0.5, 0.5], left_log=1)])
dos = right + right.reflected()
print(dos.moment(0).real)             # 1.0
print(dos.weight(-0.01, 0.01).real)  # 0.05605170...
print(dos(1e-8).real)                 # 2.46740109...
```

The density is infinite at zero, yet the weight of a shrinking interval vanishes. The real part approaches $\pm\pi^2/4$ on the two sides. For the **actual square lattice**, the [energy-domain calculation](examples/square-bath/) includes the regular background and the energy dependence of the prefactor.

![A growing square-lattice density of states, a vanishing bath damping and the step in the dispersive part](docs/figures/square-bath.png)

## From a file to observables

Zeleno also reads solver tables and time traces. The [input file](examples/read-spectrum/input.dat) gives energy relative to the chemical potential and spectral density per spin.

```python
import zeleno as z

s = z.read_density("examples/read-spectrum/input.dat")
print(z.format_report(z.diagnose_fermion(s, first_moment=1/3)))
print(s.occupation(0.125).real)  # 0.3376135223
print(s(0.))                    # -0.46209812 - 2.09439510j
g = s(z.matsubara_grid(64, beta=8))
```

The C++20 core is header-only and uses the standard library. Python calls the same routines. In C++ save the following as `band.cpp` and run `c++ -std=c++20 -Iinclude band.cpp -o band` followed by `./band`.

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
| Singular lattice spectra | [Square-lattice bath](examples/square-bath/), [Lieb flat band in imaginary time](examples/lieb-flat/), [squared logarithm in the bcc DOS](examples/bcc-peak/) |
| Disconnected bands and discrete poles | [Insulating chain](examples/ionic-chain/), [surface state](examples/subgap-state/), [BCS coherence peaks](examples/bcs-chain/), [Andreev levels](examples/matrix-andreev/), [magnetic impurity bands](examples/impurity-band/) |
| An equilibrium density | [Sum rules and occupation](examples/read-spectrum/), [retarded propagator](examples/retarded/), [Matsubara values](examples/density-iw/), [imaginary time](examples/density-tau/) |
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
