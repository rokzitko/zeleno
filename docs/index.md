# Getting started

Zeleno implements **Green's function algebra in C++20 and Python**. Construct a propagator from a spectrum or a Dyson equation, invert it and evaluate the result on the real or imaginary axis. Start with [Green's function algebra and DMFT](gf.md) for a lattice update, multiorbital inversion and solver data.

**One spectral measure** can contain discrete poles, disjoint bands, power-law thresholds and logarithmic singularities. See [Scientific motivation and related software](related.md) for the physical consequences of keeping these contributions separate.

![Local spectral density as the coupling, exchange or staggered potential increases.](figures/spectral-map.png)

**[Resonant level](../examples/bound-level/).** For a level hybridized with a semicircular band of half-width $D=1$, two bound states split off from the continuum when $g=2V^2/D^2$ exceeds unity.

**[Yu–Shiba–Rusinov states](../examples/shiba/).** For a classical magnetic impurity in a superconductor with gap $\Delta=1$, the two spin branches cross at zero energy for $\alpha=1$. The figure shows the spin-averaged spectrum.

**[Ionic chain](../examples/ionic-chain/).** A staggered potential $\pm m$ opens a gap of width $2m$ at half filling. The local spectrum is averaged over the two sublattices; $2t=1$.

Color denotes $A_\eta(\omega)=-\mathrm{Im}\thinspace G(\omega+i\eta)/\pi$ on a logarithmic scale. The broadening $\eta=0.0125$ in the respective energy units is used only to plot the analytic Green's functions.

## First calculation: extract a self-energy

The half-filled Hubbard atom at $U=2$ has one pole at each of $-1$ and $1$, both of weight $1/2$. In the particle-hole symmetric convention the bare inverse is $z$. The self-energy $z-G^{-1}$ has a **single pole at zero**, where $G$ vanishes.

```python
from zeleno import GF, Pole, Spectrum

z = GF.frequency()
G = GF(Spectrum(poles=[Pole(-1, .5), Pole(1, .5)]))
Sigma = z - G.inverse()
print(Sigma(.5j))                          # -2j
p, = Sigma.decompose().spectrum.poles
print(p.energy, p.weight.real)             # 0.0 1.0
```

```cpp
#include <zeleno/gf.hpp>
#include <iostream>

int main() {
  const auto z = zeleno::GF::frequency();
  const zeleno::GF G(zeleno::Spectrum::from_poles({{-1,.5},{1,.5}}));
  const auto Sigma = z-G.inverse();
  const auto result = Sigma.decompose();
  const auto &p = result.spectrum().poles().at(0);
  std::cout << p.energy << ' ' << p.weight.real() << '\n';
}
```

`Sigma` is a callable function. `decompose()` finds the pole from the zero of $G$ and its derivative, without choosing a width. `Sigma.to_iw(64,8)` instead evaluates the same function on a fermionic Matsubara mesh. See the [Hubbard atom](../examples/hubbard-atom/) for the imaginary-time result and the [DMFT guide](gf.md) for the corresponding Weiss-field update.

The [impurity solver tools](solvers.md) construct the same spectrum from many-body eigenstates, evaluate thermal sums and convolutions, and map a continuous bath to a finite chain. The scalar C++ routines are header-only and use the standard library. The Python functions call those routines directly.

To invert a propagator with a zero inside a band, start with the [pseudogap example](../examples/soft-zero/). The [local diagrams](diagrams.md) chapter derives the signs of particle-hole and pair propagators and the second-order self-energy. [Finite baths and error bounds](baths.md) covers complex orbital couplings, block chains and controlled scalar compression. Use the [consistency tests](diagnostics.md) to compare spectral moments, support and samples on different axes.

Run `python -m zeleno.validate` to [check the installation against many-body references](validation.md), including exact diagonalization and archived NRG Ljubljana and CT-HYB measurements of the same Anderson impurity.

## Impurity bound state in a semiconductor

Consider a host with a constant density of states of $0.5$ states per eV per spin in the intervals $[-2,-1]$ and $[1,2]$ eV. A noninteracting impurity level at $\epsilon_d=0$ hybridizes with the host with matrix element $V=1$ eV. Within the gap the hybridization function is real. The impurity state thus has zero intrinsic width, although its weight on the impurity is reduced by the admixture of host states.

With $\Delta(z)=V^2 G_{\rm host}(z)$, the impurity Green's function, the equation for the bound-state energy $E_b$ and the corresponding residue $Z_b$ are

$$
G_d(z)=\frac{1}{z-\epsilon_d-\Delta(z)},\qquad
E_b-\epsilon_d-\Delta(E_b)=0,\qquad
Z_b=\frac{1}{1-\Delta'(E_b)} .
$$

The two bands are specified on independent energy meshes. The search for a pole is restricted to the open interval between the inner band edges. The Python interface can be installed from the repository root with `python -m pip install .`.

```python
import zeleno as z

host = z.Spectrum.from_bands([
    z.Band([-2, -1], [0.5, 0.5]),
    z.Band([ 1,  2], [0.5, 0.5]),
])
V = 1.0
lo, hi = host.gaps()[0]
p, = z.bound_states(0, V**2 * host, lo, hi)
print(host.continuum(0), p.energy, p.weight.real)
```

Particle-hole symmetry implies $\Delta(0)=0$ and hence $E_b=0$. Differentiation of the spectral representation gives $\Delta'(0)=-1/2$, so that $Z_b=2/3$. The program prints `0j 0.0 0.6666666666666666`. Linear interpolation on a single mesh containing all four band edges would add one spurious state per spin in the gap and turn the bound state into a resonance.

![Host DOS, pole equation and impurity spectrum. The arrow labels give the impurity residues, including the two states outside the bands.](figures/hard-gap.png)

The equivalent C++20 program requires only the standard library. To compile and run `gap.cpp`, use `c++ -std=c++20 -Iinclude gap.cpp -o gap` followed by `./gap`.

```cpp
#include <zeleno/bath.hpp>
#include <iostream>

int main() {
  const auto host = zeleno::Spectrum::from_bands(
    {{{-2,-1},{.5,.5}}, {{1,2},{.5,.5}}});
  const auto [lo,hi] = host.gaps().at(0);
  const double V = 1.;
  const auto p = zeleno::bound_states(0.,V*V*host,lo,hi).at(0);
  std::cout << p.energy << ' ' << p.weight.real() << '\n';
}
```

`bound_states` returns the poles of the **impurity** Green's function in the specified interval. In the present model the abrupt cutoffs at the outer band edges give rise to additional poles outside the two bands. The continuum of the impurity spectrum must also be calculated from $G_d$; it differs from the host DOS. The [two-band example](../examples/hard-gap/) gives the derivation of the residue and illustrates the use of tabulated input.

## Partition of spectral weight between bound states and the continuum

![Continuous part of the local spectral density (green) and residues of the discrete poles (arrows).](figures/bound-states.png)

**Left panel.** For a [resonant level coupled to a semicircular band](../examples/bound-level/) with $D=1$ and $g=2.5$, the impurity Green's function has poles at $\pm1.25$ with residues $3/8$ each. The continuum thus accounts for only one quarter of the spectral sum rule, irrespective of the energy resolution. The continuous part of the local spectral density vanishes as a square root at both band edges. Factoring out these square roots leaves a regular function `f`:

```python
import numpy as np
import zeleno as z

g = 2.5
bath = z.Spectrum.from_bands([z.Band([-1,1], [g/np.pi]*2, .5, .5)])
p, = z.bound_states(0, bath, 1, 1+g)
x = -np.cos(np.linspace(0, np.pi, 513))
f = g/np.pi/(g*g-(2*g-1)*x*x)
band = z.Band(x, f, .5, .5, z.Interpolation.steffen)
local = z.Spectrum.from_bands([band], [p, z.Pole(-p.energy, p.weight)])
print(local.continuum_weight(-1,1), local.moment(0), local.occupation(0))
```

On refining the mesh, the continuum weight, total weight and zero-temperature occupation converge to $1/4$, $1$ and $1/2$, respectively. The pole positions and residues are independent of this refinement: the constant prefactor of the semicircular hybridization density is represented exactly by its two endpoint values.

**Right panel.** For a [classical magnetic impurity in a superconductor](../examples/shiba/), the bound-state energies are $E_\pm=\pm\Delta(1-\alpha^2)/(1+\alpha^2)$. At $\alpha=0.5$ and $\Delta=1$ the spin-averaged spectrum has poles at $\pm0.6$ with residues $0.32$ each. At the crossing, `merge_poles()` sums the residues of the coincident poles. The figure shows a finite energy interval in the wide-band limit; the spectral weight in this interval need not be unity.

The dependence of the apparent peak height on the resolution can be illustrated by broadening the positive-energy pole alone. The three columns give the Lorentzian half-width, the peak height and the total discrete weight in the gap.

```python
import zeleno as z

lines = z.Spectrum.from_poles([z.Pole(-0.6, 0.32), z.Pole(0.6, 0.32)])
positive = lines.restrict(0, 1)
for eta in (0.04, 0.01):
    print(eta, positive.broadened(0.6, eta).real, lines.weight(-1, 1).real)
```

Reducing $\eta$ by a factor of four increases the peak height $0.32/(\pi\eta)$ from $2.55$ to $10.19$. The two residues sum to $0.64$ in either case. Integrating the broadened spectrum over the gap would underestimate the discrete weight because the Lorentzian tails extend beyond the gap edges.

## Power-law singularities and pseudogaps

![The three densities of states have equal integrated weight. The solid curves are unbroadened; the dashed curves have a Lorentzian half-width of 0.08 times the half-bandwidth.](figures/power-dos.png)

Finite energy resolution rounds a divergence and fills a pseudogap. Consider the normalized DOS $\rho_r(E)=(1+r)|E/D|^r/(2D)$ for $|E|<D$, with $r>-1$. The weight $W(h)$ within $h$ of zero is $(h/D)^{1+r}$ for $0<h\le D$. It vanishes as $h\to0$ even for the inverse-square-root peak.

Split the band at zero. On $[0,D]$, `left_power=r` supplies the factor $E^r$, leaving a constant prefactor $(1+r)/(2D^{1+r})$. Reflection interchanges `left_power` and `right_power`. For a pure power law with $-1<r\le16$, `PowerBand` lets us specify the integrated weight of each half directly. Here $D=1$:

```python
import zeleno as z

for r in (-0.5, 0, 0.5):
    half = z.PowerBand(0, 1, r, weight=0.5)
    right = z.Spectrum.from_bands([half.as_band()])
    dos = right + right.reflected()
    print(r, dos.broadened(0, 0.08).real, dos.weight(-0.01, 0.01).real)
```

| Exponent $r$ | $\rho_r(0)$ | $\rho_\eta(0)$ at $\eta=0.08$ | $W(0.01)$ |
|---:|---:|---:|---:|
| $-1/2$ | Divergent | 1.24153 | 0.1 |
| $0$ | 0.5 | 0.47459 | 0.01 |
| $1/2$ | 0 | 0.22370 | 0.001 |

For $r=-1/2$, both `dos.continuum(0)` and `dos(0)` raise an exception, but `weight` integrates through the divergence. For $r=1/2$, `dos.continuum(0)` returns zero and `dos.continuum_gaps()` returns an empty list: the zero is isolated. The [power-law calculation](../examples/power-law/) gives the low-frequency Hilbert transform and the dependence on resolution.

## Band dispersion and density of states

![Dispersion and DOS per site and spin. The arrow represents the Lieb flat band.](figures/lattice-dos.png)

The dispersions and densities of states are plotted on a common energy axis for three lattices with the same half-bandwidth $D$. Solid and dashed curves denote the dispersive contributions for $\eta/D=0.01$ and $0.04$, respectively. The arrow denotes the flat-band contribution. For the square and Lieb lattices the path in the Brillouin zone is $\Gamma\to X\to M\to\Gamma$, with $\Gamma=(0,0)$, $X=(\pi,0)$ and $M=(\pi,\pi)$.

- **Chain.** A quadratic band extremum in one dimension gives rise to an inverse-square-root singularity in the DOS. The analytic Green's function `chain` is the Hilbert transform of a `Band` with both exponents equal to $-1/2$ and constant prefactor $1/\pi$.
- **Square lattice.** The saddle point at $X$ gives rise to a logarithmic van Hove singularity. The singular factors are specified by `left_log=1` above the saddle-point energy and `right_log=1` below it. An independent [integration over momentum](../examples/square-saddle/) yields the unbroadened DOS.
- **Lieb lattice.** In addition to the logarithmic singularities of the dispersive bands at $\pm D/\sqrt{2}$, the DOS contains a delta function of weight $1/3$ at zero energy. The [comparison of the three lattices](../examples/lattice-dos/) illustrates the different dependences of the peak heights on $\eta$.

In the [ionic chain](../examples/ionic-chain/) the two sublattices have the same excitation gap but different local densities of states. On a given sublattice the DOS diverges at one inner band edge and vanishes at the other. At $m=0.75$ the gap is $1.5$ and the sublattice occupations per spin are $0.11893$ and $0.88107$.

## Integrated weight of a van Hove singularity

Consider the normalized model density $\rho(E)=\log(1/|E|)/2$ on $[-1,1]$. On the positive half-axis the two entries of `density` specify the constant prefactor $1/2$. Reflection interchanges the band edges, placing the logarithmic singularity of the negative-energy branch at its upper edge.

```python
import zeleno as z

positive = z.Spectrum.from_bands([z.Band([0,1], [.5,.5], left_log=1)])
s = positive + positive.reflected()
for h in (.01, .0001, 1e-8):
    print(h, s.continuum(h).real, s.weight(-h,h).real, s(h).real)
```

The weight in $[-h,h]$ is $h[1+\log(1/h)]$. It decreases from $0.05605$ to $1.94\times10^{-7}$ as $h$ decreases from $10^{-2}$ to $10^{-8}$. The divergence of the DOS at the origin is accompanied by a discontinuity in the real part of the retarded Green's function, whose limits at $0^\pm$ are $\pm\pi^2/4$. The imaginary part diverges logarithmically.

![A singular continuum and a flat band make different contributions to the imaginary-time midpoint.](figures/lieb-flat.png)

In the [Lieb lattice](../examples/lieb-flat/) the two logarithmic singularities have energy-dependent prefactors. Both peaks extend beyond the upper limit of the figure. The contribution of a state of energy $E$ to $-G(\beta/2)$ is weighted by $1/[2\cosh(E/2T)]$. The dispersive contribution vanishes as $T\to0$, whereas the flat band at the chemical potential contributes exactly $1/6$ at all temperatures.

The [square-lattice example](../examples/square-bath/) illustrates the suppression of the low-energy hybridization strength in dynamical mean-field theory (DMFT) by a logarithmically divergent DOS. For the [body-centered cubic lattice](../examples/bcc-peak/) the leading divergence is a squared logarithm, represented by `left_log=2` and its reflection.

## Conventions and organization of the manual

Part I introduces the spectral representation and the two programming interfaces. Part II contains [worked calculations](../examples/README.md) with the input data, programs and numerical reference results. For long tables, a short extract is accompanied by the script that generates the full table. Part III discusses the physical assumptions, numerical methods and sources of error. Part IV gives the programming reference and an [index of operations](../examples/operations.md) with links to the corresponding examples.

We use $\hbar=k_{\mathrm B}=1$ throughout. If energies are measured in units of the half-bandwidth $D$, the units of time and inverse temperature are $1/D$. In thermal integrals the energy is measured from the chemical potential. Unless a spin sum is indicated, the spectral density of a canonical fermion is normalized to one state per spin and orbital.

The working directory for the chapter listings is the repository root; for each worked calculation it is the directory containing `input.dat`. The C++ compilation command is given in the first example. Numerical values quoted in the text are rounded. The files `reference.dat` contain the values used for quantitative comparisons.

- **Equilibrium observables.** The occupation of an orbital with [two bound states and a continuum](../examples/mixed-spectrum/) depends on both contributions to the sum rule. A single level provides an exact reference for [Fourier transformation in both directions](../examples/moment-convergence/).
- **Gapped spectra.** The examples cover [disjoint bands](../examples/hard-gap/), [BCS coherence peaks](../examples/bcs-chain/), [Andreev bound states](../examples/matrix-andreev/) and the distinction between the discrete spectrum of an [isolated magnetic impurity](../examples/shiba/) and [impurity bands of finite width](../examples/impurity-band/).
- **Effective impurity models.** The [lattice DOS](../examples/band-shapes/) determines the local propagator. Extraction of the [hybridization function of a dimer](../examples/hybridization/) illustrates the role of [poles of the inverse propagator](../examples/pole-separation/). In the [matrix problem](../examples/matrix-dyson/) the order of the factors matters.
- **Numerical renormalization group (NRG).** The [spectral weight of the input data](../examples/nrg-files/), the treatment of [elastic contributions](../examples/nrg-adaptive/) and the choice of [self-energy estimator](../examples/estimator-comparison/) enter the determination of [low-energy parameters](../examples/low-energy/).
- **Quench dynamics.** The [earlier-time](../examples/quench/) and [center-time](../examples/wigner/) spectra refer to the same dimer. Two further calculations illustrate the dependence of the Dyson solution on [initial correlations](../examples/contour/) and [memory truncation](../examples/memory/).

## Real frequency, imaginary frequency and imaginary time

The [spectral sum rules](../examples/read-spectrum/) example uses the following table, stored in `examples/read-spectrum/input.dat`:

```text
# energy  density
-1 0
0  0.6666666666666666667
2  0
```

The second column is the spectral density per spin. Piecewise linear interpolation gives a total spectral weight of unity, of which one third lies below the chemical potential. The worked example includes the corresponding C++ program.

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

The occupation per spin increases from $1/3$ at $T=0$ to $0.33761$ at $T=1/8$. The arrays `gr` and `gi` contain the boundary values $G^R(\omega)$ and the values $G(i\omega_n)$ of the same analytic function at positive fermionic Matsubara frequencies. The imaginary-time Green's function `gt` satisfies $-G(\beta^-)=n$. The [inverse Fourier transform](../examples/iw-roundtrip/) illustrates the calculation of $G(\tau)$ directly from positive-frequency data.

## Particle-hole symmetry of a two-pole Green's function

The half-filled Hubbard atom has two charge excitations. For $U=2$ their energies are $-1$ and $1$, with equal weights. The local Green's function is

$$
G(z)=\frac{1/2}{z+1}+\frac{1/2}{z-1}=\frac{z}{z^2-1}.
$$

The following C++ program evaluates the Green's function at the first positive Matsubara frequency for $\beta=8$ and the occupation per spin.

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

For a source file `atom.cpp` in the repository root, the commands are

```sh
c++ -std=c++20 -Iinclude atom.cpp -o atom
./atom
```

Particle-hole symmetry implies that the real part vanishes and that the occupation per spin is $1/2$. The imaginary part at the first positive Matsubara frequency is approximately $-0.34023$. To isolate the effect of particle-hole asymmetry, consider a two-pole spectrum with the same excitation energies and weights $p=3/4$ and $1-p$ at $-1$ and $1$, respectively. For $\omega>0$,

$$
G(i\omega)=\frac{2p-1-i\omega}{1+\omega^2},\qquad
n=p+(1-2p)f(1,T).
$$

The redistribution of spectral weight leaves the imaginary part unchanged at all Matsubara frequencies, although the occupation increases to $0.7498323$ at $\beta=8$. In this example the information on particle-hole asymmetry resides entirely in the real part of $G(i\omega_n)$.

## Installation and version selection

Installation of the headers and CMake configuration for use in other projects requires CMake 3.25 or newer.

```sh
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --install build
```

The following lines in the calling project's `CMakeLists.txt` select the specified version:

```cmake
find_package(zeleno 0.1.0 EXACT CONFIG REQUIRED)
target_link_libraries(my_solver PRIVATE zeleno::zeleno)
```

The option `-DCMAKE_PREFIX_PATH="$HOME/.local"` specifies the installation prefix when configuring the calling project. CMake supplies the header location and C++ standard. The basic target requires no binary library. For the matrix routines Zeleno must be configured with Eigen 3.4 or newer and `-DZELENO_WITH_EIGEN=ON`. The corresponding CMake component is `matrix`:

```cmake
find_package(zeleno 0.1.0 EXACT CONFIG REQUIRED COMPONENTS matrix)
target_link_libraries(my_solver PRIVATE zeleno::matrix)
```

The headers `<zeleno/matrix.hpp>`, `<zeleno/matrix_spectrum.hpp>` and `<zeleno/matrix_reconstruction.hpp>` provide matrix operations, matrix spectral measures and constrained matrix fits, respectively. The [block chain](baths.md), [orbital diagrams](diagrams.md) and [consistency tests](diagnostics.md) use `<zeleno/matrix_chain.hpp>`, `<zeleno/matrix_diagrams.hpp>` and `<zeleno/matrix_causality.hpp>`. The matrix routines remain header-only and can be built with the MPL-2.0 subset of Eigen 3.4 (`-DEIGEN_MPL2_ONLY`). All routines independent of Eigen are available through `<zeleno/zeleno.hpp>`.

## Python interface

The Python interface requires Python 3.10 or later and a C++20 compiler. In a virtual environment, `python -m pip install .` from the repository root builds the bindings and installs NumPy if needed. The command for a separate environment with the Eigen routines is `python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`.

```python
import zeleno as z

atom = z.Spectrum(poles=[z.Pole(-1, 0.5), z.Pole(1, 0.5)])
print(atom(1j*z.matsubara(0, 8)))
print(z.format_report(z.diagnose_fermion(
    atom, first_moment=0, temperature=0.125, measured_occupation=0.5)))
```

Both interfaces use the same C++ numerical routines. Scalar complex results retain their type even when the imaginary part vanishes. Real coordinates and real or complex samples are supplied as one-dimensional sequences. Arguments of real type accept Python and NumPy complex numbers only if their imaginary part is zero. Python sequences are normally copied; `TransformPlan.evaluate_into` uses NumPy buffers directly. Matrix routines take NumPy arrays. The C++ types are `double`, `std::complex<double>` (also named `zeleno::Complex`) and, for the optional matrix routines, `Eigen::MatrixXcd`.

`z.__version__` and `z.build_info` identify the installed version, compiler, C++ standard and Eigen support. The type declarations in `_core.pyi` are generated for that configuration. The interactive documentation, e.g., `help(z.Spectrum)` or `help(z.self_energy)`, gives argument names, defaults and physical conventions. Numerical vectors such as `s.density` and `DysonSeries.value` are independent NumPy arrays. Editing a returned array does not update the stored spectrum.

## Conventions at the interface

The reference uses Python argument names. In C++ the functions and types belong to the namespace `zeleno::`, enumerators are scoped, e.g., `Statistics::boson`, and arguments are positional. A `std::vector<zeleno::Complex>` can be passed as a `std::span<const Complex>`; a vector of real numbers requires explicit conversion. A missing crossing or an exterior integral that is undefined in isolation is represented by `std::nullopt` in C++ and `None` in Python.

In C++ a `Spectrum` owns its bands and poles. Passing a vector by value retains a separate copy, whereas `std::move` transfers its storage. The functions `s.bands()` and `s.poles()` return read-only references into the spectrum. In Python the corresponding properties are `s.bands` and `s.poles`. For a single unrestricted regular band the tabulated values are also available as `s.grid` and `s.density`. A modified density requires construction of a new spectrum and hence a new interpolant.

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
| `pole.weight` from `bath_pole` | Residue of a pole of $\Delta$ | energy squared |

### Zeros of the Green's function in a spectral gap

For the asymmetric two-pole spectrum the numerator of $G(z)$ is $z-1/2$. The gap $(-1,1)$ thus contains a zero at $1/2$, whereas the subinterval $(-1,0)$ contains none. Both are legitimate search intervals for `bath_pole`. The interval $(-2,0)$ contains a pole of $G$ and violates the gap condition. The return value distinguishes the first two cases; the third raises an exception.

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

The output is `0.5 0.75` for the first interval, followed by a message indicating the absence of a zero for the second and an error for the third. For the [asymmetric dimer](../examples/hybridization/) the residue $0.75$ equals the squared hopping matrix element. For an interacting impurity the same two-pole spectrum would be insufficient to establish this identification, since a pole of the self-energy can also give rise to a zero of $G$.

## Spectral and sampled data

- Discrete transitions enter the moments, occupations and complex-frequency values of `Spectrum` with their unbroadened weights.
- For a tabulated continuum, the errors due to the finite mesh spacing and the finite energy cutoff can be estimated separately by mesh refinement and extension of the energy range.
- The dispersion relation `kramers_kronig` acts on the signed imaginary part. An additive real constant at infinity must be supplied separately.
- An equilibrium imaginary-time Green's function and a retarded propagator of two real times obey different boundary conditions and require different Fourier transforms.
- For observables such as ratios of correlators, the covariance of numerator and denominator may dominate the error estimate. The two measurements must remain paired within each independent statistical bin.

The [worked examples](../examples/README.md) are organized by physical problem and type of input.
