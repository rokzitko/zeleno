# Zeleno

**Green's functions for quantum many-body physics** · C++20 and Python

[Download the manual (PDF)](https://raw.githubusercontent.com/rokzitko/zeleno/main/docs/zeleno.pdf) ·
[Getting started](docs/index.md) · [Green's function algebra and DMFT](docs/gf.md) · [Worked examples](examples/README.md) ·
[Impurity solver tools](docs/solvers.md) · [Local diagrams](docs/diagrams.md) · [Finite baths](docs/baths.md) ·
[Diagnostics](docs/diagnostics.md) · [Validation](docs/validation.md) · [API reference](docs/api.md) · [Operation index](examples/operations.md) · [Tests](CONTRIBUTING.md)

Zeleno represents **discrete poles and continuous bands in a single spectral measure**. Poles retain their integrated weights without artificial broadening. Separate energy meshes prevent interpolation across band gaps. Factoring out power-law divergences, pseudogaps and logarithmic van Hove singularities leaves only the regular prefactor to interpolate.

To our knowledge, Zeleno is the first general-purpose many-body library to combine these features with **scalar and matrix Green's function algebra**, including inversion and Dyson equations. See [Scientific motivation and related software](docs/related.md).

In **C++20 and Python**, `GF` and `MatrixGF` represent frequency-dependent propagators, self-energies and hybridizations. Inverting a Green's function gives another Green's function. Choose a frequency mesh when you need numerical values.

## A DMFT update in C++ and Python

Given a lattice resolvent $H$ and a trial local self-energy $\Sigma$, calculate the local propagator $G=H(z-\Sigma)$ and the new Weiss field $\mathcal G_0=(G^{-1}+\Sigma)^{-1}$. Here the DOS is uniform on $[-1,1]$ and the chemical potential cancels the Hartree shift.

```cpp
#include <zeleno/gf.hpp>
#include <iostream>

int main() {
  const auto z = zeleno::GF::frequency();
  const zeleno::GF H(zeleno::Spectrum({-1.,1.},{.5,.5}));
  const auto Sigma = .25/z;
  const auto G = H(z-Sigma);
  const auto G0 = (G.inverse()+Sigma).inverse();
  const auto Delta = z-G0.inverse();
  std::cout << Delta(zeleno::Complex(0,.5)) << '\n';  // (0,-0.27324)
}
```

```python
from zeleno import GF, Spectrum

z = GF.frequency()
H = GF(Spectrum([-1, 1], [.5, .5]))
Sigma = .25/z
G = H(z - Sigma)
G0 = (G.inverse() + Sigma).inverse()
Delta = z - G0.inverse()
print(Delta(.5j))                     # -0.2732395447j
weiss = G0.to_iw(128, beta=32)       # full Matsubara mesh
```

At $z=i/2$ the argument of $H$ is $i$, so $G=-i\pi/4$ and $\Delta=i(1-4/\pi)$. Both examples use the same header-only implementation. [Install Zeleno](#installation-and-status) or follow the [step-by-step guide](docs/gf.md).

**Worked calculations:** [Bethe lattice](examples/bethe-step/) · [General lattice DOS](examples/lattice-dmft/) · [Multiorbital DMFT](examples/matrix-dmft/) · [Solver tables](examples/sampled/) · [Mott pole](examples/hubbard-atom/)

## From poles and continua to Green's functions

`Spectrum` and `MatrixSpectrum` store the spectral measures. The same poles and bands determine the retarded and Matsubara Green's functions, imaginary-time correlation functions and occupation numbers. Their combined moments can be compared with exact sum rules.

At half filling the site-averaged density of states (DOS) of the [Lieb lattice](examples/lieb-flat/) has two logarithmic van Hove singularities and a delta function at the Fermi level. The latter accounts for one third of the spectral weight per site and spin. On the [square lattice](examples/square-bath/), the divergence of the DOS at half filling is accompanied by a **vanishing** hybridization strength in the corresponding impurity problem. For an impurity in a gapped host, the [energies and residues of the bound states](examples/hard-gap/) follow from the zeros and slopes of the inverse impurity Green's function.

![Spectral maps: poles detach from a reservoir, magnetic impurity levels cross at zero, and an insulating gap opens](docs/figures/spectral-map.png)

**Local spectral functions.** From left to right: the formation of two bound states for $g>1$ in the [resonant-level model](examples/bound-level/), the zero-energy crossing of [Yu–Shiba–Rusinov states](examples/shiba/) at $\alpha=1$, and the opening of a gap of width $2m$ in the [ionic chain](examples/ionic-chain/). The color scale is logarithmic in $-\mathrm{Im}\thinspace G(\omega+i\eta)/\pi$. The broadening $\eta=0.0125$ (in the respective energy units) is used only in the figure.

## Impurity bound state in a semiconductor

Consider a noninteracting impurity level at the chemical potential, hybridized with the valence and conduction bands of a [semiconductor](examples/hard-gap/). The two bands have equal spectral weight and the hybridization matrix element is $V=1$ eV. The following calculation uses the Python interface, installed with `python -m pip install .` from the repository root.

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

Particle-hole symmetry pins the bound state to the middle of the gap. Its residue, $Z_b=2/3$, is the probability of finding the bound electron on the impurity. Linear interpolation between the inner band edges would introduce a spurious continuum at the Fermi level. The [manual](docs/index.md) illustrates the calculation of the discrete and continuous contributions to the local spectrum in C++ and Python.

![Host DOS, solution of the pole equation in the gap and the complete impurity spectrum](docs/figures/hard-gap.png)

The arrows mark poles of the impurity Green's function. The two outer poles, just beyond the sharp band edges, each carry about 4.6% of the local weight.

## Power-law singularities and pseudogaps

![An inverse-square-root divergence, a constant DOS and a square-root pseudogap. Lorentzian broadening rounds the peak and fills the pseudogap.](docs/figures/power-dos.png)

The three bands have the same half-bandwidth $D$ and one state per spin. The dashed curves show how finite energy resolution rounds the peak and fills the pseudogap. The solid curves show the underlying DOS, which diverges at zero for $-1<r<0$, is constant for $r=0$ and vanishes at zero for $r>0$:

$$
\rho_r(E)=\frac{1+r}{2D}\left|\frac{E}{D}\right|^r,\qquad |E|<D.
$$

With $D=1$, the two entries of `density` give the constant prefactor of $E^r$ on the positive half-axis. Reflection places the same power at the upper edge of the negative-energy band.

```python
import zeleno as z

for r in (-0.5, 0, 0.5):
    c = (1 + r) / 2
    right = z.Spectrum.from_bands([z.Band([0, 1], [c, c], left_power=r)])
    dos = right + right.reflected()
    print(r, dos.weight(-0.01, 0.01).real)
```

The interval contains 10%, 1% and 0.1% of the respective spectral weights. In all three cases the weight within $h$ of zero is $(h/D)^{1+r}$ for $0<h\le D$. The [worked example](examples/power-law/) shows how the exponent determines the low-frequency Green's function and the dependence of the central DOS on the Lorentzian half-width $\eta$.

For $r>0$ the propagator vanishes at zero by symmetry. Does its inverse have a pole? The [pseudogap inversion](examples/soft-zero/) shows why a line appears only for $r>1$ and how `decompose_adaptive()` separates it from the singular continuum. At $r=1$ the apparent residue falls only logarithmically with resolution.

## Van Hove singularities and flat bands

![Chain, square and Lieb lattices with their dispersions and densities of states at two resolutions](docs/figures/lattice-dos.png)

The [three lattices](examples/lattice-dos/) have the same bandwidth. Their singularities can be distinguished by the dependence of the peak height on the Lorentzian half-width $\eta$. At the band edge of the chain the height scales as $\eta^{-1/2}$, whereas at the saddle point of the square lattice it increases only logarithmically with decreasing $\eta$. Broadening the flat band of the Lieb lattice would give a peak of height $1/(3\pi\eta)$. The arrow indicates its integrated weight, $1/3$ per site and spin.

The essential features of a two-dimensional saddle point are illustrated by the normalized model DOS $\rho(E)=\tfrac12\log(1/|E|)$ for $|E|<1$. Reflection of the positive-energy branch generates the negative-energy branch with the singularity at its upper edge:

```python
import zeleno as z

right = z.Spectrum.from_bands([z.Band([0, 1], [0.5, 0.5], left_log=1)])
dos = right + right.reflected()
print(dos.moment(0).real)             # 1.0
print(dos.weight(-0.01, 0.01).real)  # 0.05605170...
print(dos(1e-8).real)                 # 2.46740109...
```

The logarithmic divergence is integrable. The spectral weight in $[-h,h]$ is $h[1+\log(1/h)]$ and vanishes as $h\to0$. The real part of the retarded Green's function has a finite discontinuity, with limiting values $\pm\pi^2/4$ at $0^\pm$. The [square-lattice calculation](examples/square-bath/) also accounts for the regular background and the energy dependence of the prefactor.

![A growing square-lattice density of states, a vanishing bath damping and the step in the dispersive part](docs/figures/square-bath.png)

## Occupation and Green's function from a tabulated spectrum

The two columns of the [input file](examples/read-spectrum/input.dat) specify the energy relative to the chemical potential and the spectral density per spin. For this asymmetric band the zeroth and first moments are $1$ and $1/3$, respectively. The occupation at $T=1/8$ and the Green's function on the real and imaginary axes follow by spectral integration.

```python
import zeleno as z

s = z.read_density("examples/read-spectrum/input.dat")
print(z.format_report(z.diagnose_fermion(s, first_moment=1/3)))
print(s.occupation(0.125).real)  # 0.3376135223
print(s(0.))                    # -0.46209812 - 2.09439510j
g = s(z.matsubara_grid(64, beta=8))
```

![Occupied spectral density at T = 1/8 and occupation per spin as a function of temperature](docs/figures/read-spectrum.png)

The Python interface calls the same header-only C++20 routines as the following program. This calculation requires only the standard library. To compile and run `band.cpp` from the repository root, use `c++ -std=c++20 -Iinclude band.cpp -o band` followed by `./band`.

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

## Applications

![Bulk and surface densities of states of a dimerized chain. The highlighted site is the observation point.](docs/figures/chain-ends.png)

**Surface state of a [dimerized chain](examples/subgap-state/).** The hoppings alternate between $t$ and $u=2t$. The bulk DOS diverges at all four band edges, whereas the end-site DOS vanishes there for either termination. With a weak first bond the continuum carries only one quarter of the end-site weight. The remaining three quarters reside in a single state at zero energy.

| Physical system or input | Calculations |
|---|---|
| Singular lattice spectra | [Square-lattice bath](examples/square-bath/), [Lieb flat band in imaginary time](examples/lieb-flat/), [squared logarithm in the bcc DOS](examples/bcc-peak/) |
| Disconnected bands and discrete poles | [Insulating chain](examples/ionic-chain/), [surface state](examples/subgap-state/), [BCS coherence peaks](examples/bcs-chain/), [Andreev levels](examples/matrix-andreev/), [magnetic impurity bands](examples/impurity-band/) |
| An equilibrium density | [Sum rules and occupation](examples/read-spectrum/), [retarded propagator](examples/retarded/), [Matsubara values](examples/density-iw/), [imaginary time](examples/density-tau/) |
| Transition energies and weights | [Broadening](examples/broaden-lines/), [NRG twist averaging](examples/nrg-observables/), [thermal convolution](examples/thermal-mesh/) |
| Local correlation functions | [Static and dynamic diagrams](examples/local-diagrams/), [complex orbital vertices](examples/matrix-vertex/), [causality across frequencies](examples/causal-samples/) |
| Finite impurity baths | [Controlled compression](examples/controlled-bath/), [matrix star and block chain](examples/matrix-block-chain/), [orbital elimination and derivatives](examples/matrix-downfold/) |
| A solver table | [Sampled functions](examples/sampled/), [Fourier round trip](examples/iw-roundtrip/), [self-energy extraction](examples/dyson-grid/), [quasiparticle weight](examples/measured-sigma/) |
| A lattice or impurity model | [Resonant level](examples/resonant-level/), [DMFT update](examples/bethe-step/), [coupled orbitals](examples/matrix-orbitals/), [Nambu symmetry](examples/matrix-nambu/) |
| Correlations and uncertainties | [Bose zero mode](examples/oscillator/), [two-time dynamics](examples/wigner/), [paired error propagation](examples/fit-errors/) |

The [worked examples](examples/README.md) include the exchange of Green's functions with TRIQS, constrained spectral reconstruction, the identification of poles in the hybridization function and the solution of contour Dyson equations. Each example specifies the conventions, input data, programs and numerical reference values.

## Related software

- [TRIQS](https://triqs.github.io/triqs/latest/) provides mesh-based Green's functions and an ecosystem of impurity solvers and DMFT applications. Zeleno can [exchange data with TRIQS](examples/triqs/).
- [GfTool](https://gftools.readthedocs.io/en/stable/) provides analytical lattice Green's functions, densities of states and tools for working with pole expansions.
- [Piecewise.jl](https://christopheberthod.github.io/Piecewise.jl/dev/) and [PiecewiseHilbert.jl](https://christopheberthod.github.io/Piecewise.jl/dev/hilbert.html) represent piecewise functions with logarithmic and power-law singularities and compute their Hilbert transforms.
- [SpectralMeasures.jl](https://github.com/JuliaApproximation/SpectralMeasures.jl) computes discrete and continuous spectral contributions for structured infinite-dimensional operators.
- [ApproxFun.jl](https://juliaapproximation.github.io/ApproxFun.jl/stable/) supports numerical function approximation in weighted spaces, including algebraic and logarithmic weights.

The [manual](docs/related.md#related-software) discusses these approaches, with a Lieb-lattice comparison and references to the original work.

## Installation and status

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --install build
```

Use `find_package(zeleno 0.1.0 EXACT CONFIG REQUIRED)` and `target_link_libraries(my_solver PRIVATE zeleno::zeleno)`.
For matrix operations and moment fits install Eigen 3.4 or newer and add `-DZELENO_WITH_EIGEN=ON` to CMake, or run `python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`.
See [installation and version selection](docs/index.md) for CMake components.

Run `python -m zeleno.validate` after installing the Python package. The [scientific validation suite](docs/validation.md) compares equilibrium and time-dependent observables with independent calculations and includes measurements from NRG Ljubljana and TRIQS/CTHYB. It runs offline. Use `--json` for the numerical discrepancies, tolerances and build information.

## Application: resolving the Anderson impurity resonance

[SIAM-PT](https://github.com/rokzitko/SIAM-PT) integrates the interaction expansion of the symmetric Anderson impurity through [twentieth order](https://github.com/rokzitko/SIAM-PT/blob/main/docs/twentieth.md) in the wide band. At $U/\Gamma=12$ the quasiparticle residue is only 0.032. Zeleno's [`check_moments`](docs/diagnostics.md#moments-and-support) selects a consistent prefix of the low-energy coefficients for a [reconstruction of the spectral curvature](https://github.com/rokzitko/SIAM-PT/blob/main/docs/damping.md). Even this information leaves considerable freedom in the line shape.

The [resummation study](https://github.com/rokzitko/SIAM-PT/blob/main/docs/resum.md) uses `check_joint` to detect a Padé reconstruction with the physical sign on a frequency grid but incompatible with a positive spectral measure. [`pick_witness`](docs/diagnostics.md#a-direction-that-excludes-uncertain-samples) tests whether the violation persists under changes of the data. [`fit_spectral_weights`](docs/diagnostics.md#fitting-complex-frequency-samples) constructs one nonnegative self-energy measure of prescribed mass; [`pick_disk`](docs/diagnostics.md#one-unknown-frequency) bounds what other measures can predict at an unsampled frequency. At zero temperature two [explicit spectra](https://github.com/rokzitko/SIAM-PT/blob/main/docs/pinned.md) reproduce the same local derivatives, double occupancy and 238 self-energy values, yet their broadened half-widths differ by 43%.

The [NRG precision benchmark](https://github.com/rokzitko/SIAM-PT/blob/main/docs/precision.md) uses [`improved_self_energy`](docs/dyson.md) and `dyson` on four fermion correlators measured in each run. At zero interaction the composite correlator gives the full second-order self-energy coefficient. An independent solution of each free Wilson chain separates bath discretization from the error in computing this correlator. The [reproduction guide](https://github.com/rokzitko/SIAM-PT/tree/main/benchmarks) includes the complex samples and commands for both solvers.

The initial 0.1 series is under development. See the [coverage inventory](ROADMAP.md) and [diagnostic guide](docs/diagnostics.md).
Licensed under [GPL-3.0-or-later](LICENSE).
