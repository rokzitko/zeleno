# Green's function algebra and DMFT

`G.inverse()` returns a Green's function. You can subtract a self-energy from it, invert the result, then evaluate on a Matsubara grid or take a retarded boundary value. The same operations work for scalar and orbital-matrix propagators in C++20 and Python.

| Starting point | First operation | Worked calculation |
|---|---|---|
| Spectrum with bands or poles | `G = GF(spectrum)` | [Hubbard atom](../examples/hubbard-atom/) |
| Impurity level and bath | `G = (z - ed - Delta).inverse()` | [Two-level system](../examples/gf-algebra/) |
| Lattice DOS and trial self-energy | `G = H(z + mu - Sigma)` | [General lattice DMFT](../examples/lattice-dmft/) |
| Local propagator and self-energy | `G0 = (G.inverse() + Sigma).inverse()` | [Bethe lattice](../examples/bethe-step/) |
| Orbital Hamiltonians | `Gk = (z + mu - hk - Sigma).inverse()` | [Two-orbital DMFT](../examples/matrix-dmft/) |
| Complex samples from a solver | `G0.self_energy(G)` | [Frequency meshes](../examples/sampled/) |

## One lattice update

Take a normalized, per-spin lattice DOS $\rho$ and a momentum-independent self-energy. Let $H$ denote the Hilbert transform of the DOS, $\epsilon_d$ its mean, and $\mathcal G_0$ the Weiss field passed to the impurity solver:

$$
q=z+\mu-\Sigma(z),\qquad H(q)=\int\frac{\rho(E)\thinspace dE}{q-E},
\qquad G_{\rm loc}(z)=H(q).
$$

$$
\mathcal G_0^{-1}=G_{\rm loc}^{-1}+\Sigma,\qquad
\Delta=z+\mu-\epsilon_d-\mathcal G_0^{-1}.
$$

Here the energies in $\rho$ are **bare dispersions**. If the file already measures them from $\mu$, set `mu` to zero and use the mean in that same convention. Include a Hartree contribution in $\Sigma$ or absorb it into the one-body energies once. With the convention above it enters $q$ and drops out of the explicit subtraction for the Weiss field.

### C++20

Save this example as `step.cpp`. From the repository root, compile with `c++ -std=c++20 -Iinclude step.cpp -o step` and run `./step`. The scalar implementation requires only the standard library.

```cpp
#include <zeleno/gf.hpp>
#include <iostream>

int main() {
  using zeleno::GF;
  const auto dos = zeleno::Spectrum::from_bands({
    {{-2.,-1.},{.5,.5}}, {{0.,1.},{.5,.5}}
  });
  const GF H(dos);
  const auto z = GF::frequency();
  const double mu = .35, ed = dos.moment(1).real();
  const auto Sigma = .1 + .16/z;
  const auto G = H(z + mu - Sigma);
  const auto G0 = (G.inverse() + Sigma).inverse();
  const auto Delta = z + mu - ed - G0.inverse();

  const auto iw = zeleno::matsubara_grid(8,16.);
  const auto values = Delta(iw);
  std::cout << values.front() << '\n';  // (0.397296,-0.671826)
}
```

In an installed CMake project link `zeleno::zeleno`. The scalar API is available through `<zeleno/gf.hpp>` and the umbrella `<zeleno/zeleno.hpp>`. `GF` is a value type. An expression owns its operands and can be returned from a function, even when constructed from temporaries. Copies share immutable spectral data. Pass `std::move(dos)` into the constructor when transferring a large table you no longer need.

### Python

Install with `python -m pip install .` from the repository root. The following program uses the same conventions and numerical kernels:

```python
import numpy as np
import zeleno as zl

dos = zl.Spectrum.from_bands([
    zl.Band([-2, -1], [.5, .5]), zl.Band([0, 1], [.5, .5])
])
H = zl.GF(dos)
z = zl.GF.frequency()
mu, ed = .35, dos.moment(1).real
Sigma = .1 + .16/z
G = H(z + mu - Sigma)
G0 = (G.inverse() + Sigma).inverse()
Delta = z + mu - ed - G0.inverse()

iw = zl.matsubara_grid(8, beta=16)
print(Delta(iw)[0])                  # 0.397296... - 0.671826...j
weiss = G0.to_iw(8, beta=16)
np.testing.assert_allclose(weiss.values[8:], G0(iw))
np.testing.assert_allclose(Delta.high_frequency(1), [0, 0, 13/12], atol=1e-14)
```

The two bands have mean $-1/2$ and variance $13/12$. The absence of a constant in $\Delta$ checks the level convention; its $1/z$ coefficient checks the hopping scale. In a self-consistency loop, solve the impurity problem with `G0`, obtain a new self-energy and repeat the lattice update. The programs above perform one update with a prescribed trial self-energy.

![Two bands, sampled local propagator and complex hybridization for one DMFT update.](figures/lattice-dmft.png)

The [independent reference](../examples/lattice-dmft/) integrates each box by a logarithm. The relation $\Delta=t^2G_{\rm loc}$ applies to the [semicircular DOS](../examples/bethe-step/) of half-width $2t$; a general DOS requires the inverse.

## What a GF stores

An explicit `GF` or `MatrixGF` represents

$$
F(z)=az+b+\int\frac{dA(E)}{z-E}.
$$

`Spectrum` and `MatrixSpectrum` hold $dA$, including integrated residues. The coefficients $a$ and $b$ store terms which cannot be encoded by a finite spectral measure. A canonical fermion has $a=b=0$ and unit total mass. A self-energy can have $b=\Sigma_\infty$, and a canonical inverse has $a=1$ or $I$. In particular the coefficients have different physical dimensions.

| Operation | C++ | Python |
|---|---|---|
| Pure spectral transform | `GF(s)` | `GF(s)` |
| Static shift plus spectrum | `GF(s, hartree)` | `GF(s, constant=hartree)` |
| Affine function plus spectrum | `GF(s, b, a)` | `GF(s, constant=b, linear=a)` |
| Frequency variable | `GF::frequency()` | `GF.frequency()` |
| Matrix frequency | `MatrixGF::frequency(n)` | `MatrixGF.frequency(n)` |
| Scalar composition | `H(q)` | `H(q)` |
| Inverse | `G.inverse()` | `G.inverse()` |
| Recover representation | `F.decompose(grid)` | `F.decompose(grid)` |
| Read coefficients and measure | `D.linear()`, `D.constant()`, `D.spectrum()` | `D.linear`, `D.constant`, `D.spectrum` |

Addition, subtraction, unary minus, complex scaling and division by a nonzero scalar build expressions. `c/G` means `c * G.inverse()`. `H(q)` with a scalar GF argument composes two functions; with a number it evaluates the function. `G.inverse().inverse()` returns the original function. A scalar shift of a matrix adds that scalar times the identity. Matrix constants can be added and subtracted on either side.

Arithmetic is **lazy**: no grid, fit or pole search is needed to evaluate a new expression. `is_spectral()` in C++ or `is_spectral` in Python indicates whether the representation is already explicit. Use `decompose()` to request one. The result is itself a GF and its `spectrum` can be passed to the spectral integration and exchange routines. Save the two polynomial coefficients separately if saving only the measure.

## Inverting a spectral representation

For a pure spectrum with moments $M_j=\int E^j\thinspace dA(E)$ and invertible $M_0$, the leading terms follow by multiplying Laurent series:

$$
G^{-1}(z)=zB-BM_1B+\frac{BM_1BM_1B-BM_2B}{z}+O(z^{-2}),
\qquad B=M_0^{-1}.
$$

This keeps the input normalization, including nonunit spectral mass. For a normalized scalar propagator the result is $z-M_1-\Delta(z)$ with total bath weight $M_2-M_1^2$. The imaginary part of a causal retarded propagator is nonpositive; the inverse has the opposite sign. **It is the function $G(z)$ that is inverted, never the density $A(E)$.**

### Lines and zeros

In an open interval outside the support of a positive scalar spectrum, $G'(x)=-\int dA(E)/(x-E)^2<0$. A zero $x_j$ produces a line of weight $1/G'(x_j)$ in the inverse. The weights returned by `bath_poles` instead belong to the negative inverse of the normalized propagator. For $N$ distinct positive lines the inverse has $N-1$ interlacing lines. No energy grid is needed.

```python
from zeleno import GF

z = GF.frequency()
G = (z + .5 - .75/(z - .5)).inverse()
local = G.decompose()
print([(p.energy, p.weight.real) for p in local.spectrum.poles])
# [(-1.0, 0.75), (1.0, 0.25)]
inv = local.inverse().decompose()
pole, = inv.spectrum.poles
print(inv.linear, inv.constant, pole.energy, pole.weight.real)
# (1+0j) (0.5+0j) 0.5 -0.75
```

![The two local poles bracket a zero. The same energy is a pole of the inverse with negative residue.](figures/gf-algebra.png)

The [two-level example](../examples/gf-algebra/) recovers the bath by subtracting this inverse from $z-\epsilon_d$. For an interacting propagator, the inverse contains **both** bath and self-energy poles. A [Mott pole](../examples/hubbard-atom/) can account for the entire inverse residue. Use known self-energy information to [separate coincident poles](../examples/pole-separation/).

### Continua and accuracy

On the regular part of a band the jump across the real axis gives

$$
A_{G^{-1}}(E)=-\frac{A_G(E)}{|G^R(E)|^2},\qquad
A_{G^{-1}}(E)=-[G^R(E)]^{-1} A_G(E) \left([G^R(E)]^{-1}\right)^\dagger
\quad\text{(matrix)}.
$$

`decompose(grid)` samples this jump on an increasing **real energy** mesh spanning every band. Include an interior point in each connected continuum interval. Endpoints are added automatically, as are scalar density nodes and embedded line energies. Each interval receives its own piecewise-linear interpolant. Open gaps stay empty except for explicit lines. At a scalar hard cutoff the resolvent diverges logarithmically and its inverse tends to zero.

Alternatively, `decompose_adaptive()` refines the density separately on each interval and checks the total spectral weight against the high-frequency expansion. An optional mesh seeds the search around known narrow features. See [Spectral operations for impurity solvers](solvers.md) for tolerances and limitations.

```python
import numpy as np
from zeleno import GF, Spectrum

G = GF(Spectrum([-2, -1, 1, 2], [1, 0, 0, 1]))
Delta = GF.frequency() - G.inverse()
for n in (257, 1025, 4097):
    D = Delta.decompose(np.linspace(-2, 2, n))
    pole, = D.spectrum.poles
    print(n, pole.weight.real, abs(D(.5j) - Delta(.5j)))
```

The [gap pole](../examples/gapped-bands/) has weight $1/(2\log 2-1)$ at every resolution. Only the continuum is tabulated. Check its convergence by refining the grid, comparing complex values away from the real axis and checking moments against `high_frequency`. Refine especially near narrow resonances and sharp thresholds. For direct evaluation, `Delta(.5j)` avoids this interpolation altogether.

**Scope of decomposition.** The inverse search supports nonnegative scalar measures of nonzero mass and positive semidefinite matrix measures with positive definite mass. The reverse operation supports a Dyson denominator $zI-h-D(z)$ with Hermitian $h$ and a positive spectral measure for $D$. It includes exterior bound states. Scalar affine inverses with real poles are also supported. A signed or complex correlator may have non-real zeros; a general composition has no automatic decomposition. Evaluate these expressions lazily.

The gap search does not find embedded zero modes within a connected continuum or classify threshold zeros. Use the continuum reconstruction only when the inverse density is regular on the chosen mesh and all isolated inverse poles lie in resolved gaps or at isolated matrix levels. In particular a pseudogap at one knot need not split the support. A rank-deficient matrix jump requires a separate limiting analysis. Singular evaluations and unresolved gap roots raise exceptions. At a pole of a directly supplied scalar measure the reciprocal has the limiting value zero; individual terms of a more general expression can still be undefined at a common singularity.

## Matrix Green's functions

Include `<zeleno/matrix_gf.hpp>` and link `zeleno::matrix` with Eigen enabled. For Python, install with `python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`. The [two-orbital programs](../examples/matrix-dmft/) average two momentum sectors:

$$
Q=zI-h-\Sigma,\qquad
G=\tfrac12\left[(Q-T)^{-1}+(Q+T)^{-1}\right],\qquad
\Delta=TQ^{-1}T.
$$

The last equality follows by eliminating the other site of the dimer. It tests the order of the matrix factors even if $T$ and $Q$ do not commute. With `z = MatrixGF::frequency(2)`, form `q = z-h-Sigma` and `G = ((q-t).inverse() + (q+t).inverse())/2.` in C++. Python uses `MatrixGF.frequency(2)` and the same arithmetic. A real chemical potential contributes $+\mu I$ in the particle basis. In a particle-hole basis supply the actual charge matrix.

`inverse()` solves $G X=I$ with a pivoted factorization. It does not invert individual entries. An ill-conditioned inverse can issue a numerical warning, and a numerically singular matrix raises an error. For explicit residual and reciprocal condition estimates use the [matrix Dyson routines](dyson.md). A rank-deficient line of $G$ can coexist with an inverse pole in a different orbital combination; see the [coincident zero and pole](../examples/matrix-coincidence/).

## Frequency meshes and solver data

- `G(w)` at real `w` is the retarded boundary value. To plot a finite instrumental width, evaluate at `w + i eta`. Only this evaluation includes the offset.
- `G(points)` accepts a sequence of real or complex arguments. C++ accepts read-only spans and returns a vector. Python returns a complex NumPy array, with shape `(N, d, d)` for `MatrixGF`. No ordering is required for evaluation.
- Scalar `G.to_real(omega, eta)` returns `RealFrequencyGF` with increasing real coordinates. `G.to_iw(count, beta)` returns `MatsubaraGF` on the **full** mesh. Pass bosonic statistics for the periodic grid including its zero mode.
- `RealFrequencyGF.inverse()` and `MatsubaraGF.inverse()` reciprocate the existing complex samples. Sums and differences check coordinates, statistics and offset or inverse temperature. A zero sample invalidates the reciprocal and the exception identifies its index. In imaginary time the inverse is a convolution inverse. Use `to_iw` on `ImaginaryTimeGF` before frequency inversion.

For measured solver data, `G0.self_energy(G)` evaluates the inverse difference with cancellation diagnostics. `G0.inverse() - G.inverse()` on sampled objects first rounds the two arrays independently. Neither operation performs analytic continuation. A finite list of Matsubara samples cannot determine the discrete spectral lines. See [solver tables](../examples/sampled/) and [data exchange](exchange.md).

## High-frequency checks

`F.high_frequency(n)` returns $[a,b,M_0,\ldots,M_{n-1}]$, with two moments by default. These are formal coefficients, computed from the represented spectra rather than fitted on a mesh. Inverting a pure spectral transform requires two additional input moments. The spectral order limit is 32. The leading nonzero coefficient must be invertible, and the result must grow at most linearly. For scalar composition the argument must have a nonzero linear term.

Even a well-conditioned inverse can lose a small bath through subtraction. At $z=10^{12}i$ a term of order $1/z$ is smaller than the spacing of representable values near $z$. In high-frequency sums the algebra separates the affine parts of pure spectral inverses. With $F=zG-M_0$ and $Q=zF-M_1$, it integrates the energy-weighted numerators directly and uses

$$
G^{-1}=zB-BM_1B-B(Q-FG^{-1}F)B.
$$

The scalar form centers the energies before integration. This preserves the small dynamic remainder in expressions such as `z - ed - G.inverse()` and `q - ed - H(q).inverse()`. It cannot correct missing input weight: a mass error in $G$ changes the coefficient of $z$ in the inverse. Inspect the input sum rules before interpreting a growing hybridization. The [Dyson reference](dyson.md) gives the pointwise diagnostics, normalization conventions and pole algorithms.
