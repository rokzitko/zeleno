# Green's function algebra and DMFT

`G.inverse()` returns a Green's function. You can subtract a self-energy from it, invert the result, then evaluate on a Matsubara grid or take a retarded boundary value. The same operations work for scalar and orbital-matrix propagators in C++20 and Python.

| Starting point | First operation | Worked calculation |
|---|---|---|
| Spectrum with bands or poles | `G = GF(spectrum)` | [Hubbard atom](../examples/hubbard-atom/) |
| Impurity level and bath | `G = (z - ed - Delta).inverse()` | [Two-level system](../examples/gf-algebra/) |
| Lattice DOS and trial self-energy | `G = H(z + mu - Sigma)` | [General lattice DMFT](../examples/lattice-dmft/) |
| Local propagator and self-energy | `G0 = (G.inverse() + Sigma).inverse()` | [Bethe lattice](../examples/bethe-step/) |
| Orbital Hamiltonians | `Gk = (z + mu - hk - Sigma).inverse()` | [Two-orbital DMFT](../examples/matrix-dmft/) |
| A zero at a soft band edge or inside a band | `G.inverse().decompose_adaptive()` | [Inverse of a pseudogap](../examples/soft-zero/) |
| Orbitals to retain | `D.schur_complement(keep).inverse()` | [Downfolding a dimer](../examples/matrix-downfold/) |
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

## Products and frequency derivatives

`A*B` means $A(z)B(z)$ in the written order. For `MatrixGF` this is matrix multiplication, including multiplication by a constant orbital matrix on either side. It differs from both a convolution of two spectra and a Matsubara sum over a product. For example, $(z-E)^{-2}$ is a well-defined function off the pole but has no ordinary finite spectral measure. Both decomposition methods reject general products. `high_frequency` multiplies Laurent series in order and requires every intermediate result to grow at most linearly.

`G.derivative(z)` gives $dG/dz$ at one point. `G.divided_difference(z,w)` gives $D_{zw}G=[G(z)-G(w)]/(z-w)$, with the derivative at coincidence. For a spectral representation,

$$
D_{zw}G=a-\int\frac{dA(E)}{(z-E)(w-E)}.
$$

This formula applies away from the support and explains the minus sign of a line's contribution. On the smooth part of the cut the derivative is the derivative of the retarded boundary value. Integration by parts transfers the derivative to the density and adds boundary terms. For singular bands one first multiplies by $(E-E_{\min})(E_{\max}-E)$ to keep the differentiated weight integrable. Near a soft algebraic edge the derivative is already integrable there, so only the factor at the opposite edge is needed. This avoids dividing a small difference by the distance to the soft edge. At an endpoint or a kink use limits from the complex plane.

For nearby arguments on the same analytic branch, the code integrates the derivative along their connecting segment using four-point Gauss quadrature. Close to an interior knot $e$ it can first separate the value of the interpolated prefactor at $e$, retaining the edge factors and the original interpolation slopes. The remaining prefactor vanishes at $e$ and can be divided by $E-e$ before integration. Thus a redundant knot in a flat band leaves the derivative unchanged, while an actual change of slope retains its logarithmic contribution. Points on opposite rims can have a finite jump; replacing their difference by a derivative would be incorrect. The algebra uses

$$
\begin{aligned}
D_{zw}(AB)&=(D_{zw}A)B(w)+A(z)D_{zw}B,\\
D_{zw}(A^{-1})&=-A(z)^{-1}(D_{zw}A)A(w)^{-1}.
\end{aligned}
$$

For scalar composition multiply $D_{q(z),q(w)}H$ by $D_{zw}q$. At a full-rank pole of an explicit operand the inverse has a removable zero with derivative equal to the inverse residue. The [dimer calculation](../examples/matrix-downfold/) checks the divided difference at frequencies just one floating-point spacing apart.

```python
import zeleno as z

x = z.GF.frequency()
g = x*(x-1).inverse()*(x+1).inverse()
print(g.derivative(.5j))                      # -0.48
print(g.divided_difference(.5j,.5000000000000001j))
```

### Adjoint, reflection and orbital basis

For complex $z$ off the real axis, the conventions are

| Expression | Result |
|---|---|
| `G.adjoint()` | $G(\bar z)^\dagger$ |
| `G.transpose()` (matrix) | $G(z)^T$ |
| `G.reflected()` | $G(-z)$ |
| `G.project(U)` (matrix) | $U^\dagger G(z)U$ |

The analytic adjoint conjugates scalar coefficients and takes matrix adjoints, reversing products. A Hermitian spectral measure with Hermitian polynomial coefficients is invariant. Reflection changes the sign of the linear coefficient and gives **minus** the reflected measure: $1/(-z-E)=-1/(z+E)$. Thus `G.reflected()` and `GF(G.spectrum.reflected())` have opposite signs for a pure scalar transform. A real argument selects the upper rim of the new function, corresponding to the lower rim at the reflected frequency. A Nambu particle-hole transformation can also require a permutation of indices.

The $d\times k$ matrix `U` has orthonormal columns in the original basis. For $k=d$ it rotates the orbitals. For $k<d$ projection generally does not commute with inversion. Partition the denominator $D=G^{-1}$ in the order of the retained and discarded orbitals:

$$
D=\begin{pmatrix}A&B\\
C&F\end{pmatrix},\qquad
G_{\rm kept}=(A-BF^{-1}C)^{-1}.
$$

`D.schur_complement(keep)` returns the denominator in parentheses, in the specified order of distinct zero-based indices. Only $F$ must be invertible to form it; evaluating its inverse also requires an invertible Schur complement. Use `G.project(U)` instead when the full propagator is already available.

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

### Embedded and threshold zeros

A zero of the density need not be a zero of the propagator. Even when $G^R(e)=0$, the inverse need not have an atom at $e$. For a nonnegative scalar measure define

$$
J_e=\int\frac{dA(E)}{(E-e)^2}.
$$

`embedded_zeros(s)` looks for zeros of $G^R$ at soft knots and thresholds of `s`. Each `InverseZero` gives the `energy` and the **positive** `weight` $1/J_e$ of the pole in $-1/G$, with zero weight for divergent $J_e$. The residue of $1/G$ has the opposite sign. With `embedded_zeros(s,level)` the input instead represents $\Delta$ and the zero condition is $e-\mathrm{level}-\Delta^R(e)=0$. The residue of the impurity propagator is then $1/(1+J_e)$. No unit-mass normalization is applied. These rules follow by taking the limit of $i\eta$ times the reciprocal at $e+i\eta$. The open-gap search remains separate.

Write $A(e\pm d)\sim c_\pm d^{p_\pm}$ for $d>0$. The fields `left_power`, `right_power`, `left_coefficient` and `right_coefficient` describe the **input** density, including zeros of the interpolating polynomial. An absent side has power $+\infty$ and coefficient zero. Let $r=\min(p_-,p_+)$. The leading behaviors for the inverse continuum on a side with power $p$ are:

| Local behavior | Inverse continuum, up to a constant | Atom |
|---|---|---|
| $0<r<1$ | $d^{p-2r}$ | absent |
| $r=1$ | $d^{p-2}/\log^2(W/d)$ | absent |
| $r>1$ | $d^{p-2}$ | present |

Here $W$ is a fixed energy scale. For $r<1$ the nonanalytic Hilbert transform dominates the linear term in the denominator. At $r=1$ the two powers coincide and the real part acquires a logarithm. For $r>1$ the slope is finite. Thus for $1<r<2$ a genuine line and a divergent but integrable density coexist at the same energy.

```python
import zeleno as z

edge = z.Band([0,1],[1,1],left_power=2)
def bath(w):
    return z.Spectrum.from_bands([edge],[z.Pole(.5,w)])

root, = z.embedded_zeros(bath(.25),level=1.)
print(root.energy,root.weight)                # 0, 1/3
den = z.GF.frequency()-1-z.GF(bath(.25))
print(den.inverse().decompose_adaptive().spectrum.moment(0))  # approximately 1
s = bath(.25-2**-55)
assert s(0) == -1 and (z.GF.frequency()-1-z.GF(s))(0) == -2**-54
```

For density $E^2$ on $[0,1]$ and a line of weight $w$ at $1/2$, the denominator at level 1 is $D(0)=-1/2+2w$. At $w=1/4$ this vanishes and $J_0=2$. The [symmetric pseudogap](../examples/soft-zero/) illustrates a zero inside a connected band.

Use `decompose_adaptive()` to retain these contributions. The output separates each line from bands with the appropriate edge factors. Near a soft knot, cancellation between the two sides can obscure even the sign of the real part. The identity

$$
G(z)=G(e)+(z-e)\int\frac{dA(E)}{(E-e)(z-E)}
$$

isolates the constant term. On adjoining panels Zeleno divides the interpolating polynomial or the factored power by $E-e$ before integration. The frequency, level, interpolation terms and discrete lines enter a common compensated sum. For poles and elementary inverse moments at a one-sided power-law edge, fused multiply-add operations also recover the rounding residuals of the divisions.

In the last two lines of the example, decreasing $w$ by $2^{-55}$ gives $D(0)=-2^{-54}$, although the separately rounded $\Delta(0)$ is still $-1$. Here `embedded_zeros(s,1.)` reports unresolved detuning. Rounding a nonrepresentable critical level can also trigger this diagnostic.

#### Resolving the crossover near $r=1$

For $p=r$ close to one, set $\delta=|r-1|$ and denote the distance to the node by $x$. The inverse density in magnitude is $x^{\delta-1}f(x)$. Although integrable for $\delta>0$, a constant prefactor would put a fraction $2^{-\delta}$ of the weight of $[0,h]$ below $h/2$. Merely refining a linear mesh towards the node can miss appreciable weight.

For $0<\delta\ll1$ retain the terms proportional to $x^r$ and $x$ in the denominator on the innermost interval. After factoring out $x^{\min(1,r)}$ the remaining complex amplitude $D$ is linear in $t=(x/h)^\delta$. Since $x^{\delta-1}\thinspace dx=h^\delta\thinspace dt/\delta$, integrating the inverse squared magnitude along this straight segment gives the weighted mean

$$
\bar f=\sqrt{f(0)f(h)}\frac{\theta}{\sin\theta},
$$

where $\theta$ is the absolute change of phase of $D$, with ratio one at $\theta=0$. The continuum weight on this side up to $h$ is therefore $h^\delta\bar f/\delta$ in magnitude.

To resolve the distribution of this weight, write $D(t)/D(0)=1-q e^{i\phi}t$. For $q<1$, expansion of $1/|1-q e^{i\phi}t|^2$ and termwise integration give

$$
\frac{1}{f(0)}\int_0^t f(hv^{1/\delta})\thinspace dv
=\sum_{n=0}^\infty q^n
\frac{\mathrm{sinc}[(n+1)\phi]}{\mathrm{sinc}(\phi)}t^{n+1},
\qquad \mathrm{sinc}(x)=\frac{\sin x}{x}.
$$

The $n=0$ term fixes the leading edge power and coefficient. As $q$ approaches one, many more terms are needed. Zeleno approximates the sum over $n\ge1$ by eight-point Gaussian quadrature for the geometric weight $q^n$ (Meixner polynomials). It omits nodes beyond the first zero of the sine factor and rescales the remaining weights and exponents to match the integral and its derivative at $t=1$. The result is a sum of power-law bands of the same sign, with no artificial pole. At $r=1$ the denominator instead contains $x\log x$ and $x$. An integrable inverse logarithm matches the asymptotic integral and the density at $h$.

These are local approximations, not pointwise error bounds below $h$. For $\delta>0$ the matching is used for $\delta<0.05$ at the origin and $\delta<0.2$ elsewhere. If the nearest other knot, pole or boundary is one energy unit away, the matching distance is normally $10^{-120}$ at the origin but about $10^{-12}$ at $e=0.25$, where floating-point spacing limits the available range.

For example, shift the normalized [symmetric pseudogap](../examples/soft-zero/) with $r=0.99$ to $e=0.25$. An independent reference in half-bandwidth units follows by substituting $u=(E-e)^2$ in the spectral integral:

$$
-\mathrm{Im}\thinspace G(e+i\eta)=
\frac{1}{\eta}{}_2F_1(1,a;a+1;-\eta^{-2}),\qquad a=(1+r)/2.
$$

With default tolerances the reconstructed inverse has relative errors below $10^{-9}$ at $\eta=10^{-16}$ and about $2\times10^{-7}$ at $\eta=10^{-25}$ in this example. At $\eta=10^{-55}$ the error reaches $1.2\times10^{-3}$, despite a total weight accurate to a few parts per million. Center the input at the node when probing many decades below $h$. Compare with the original lazy inverse, tighten the absolute tolerance on the prefactor as well as `rtol`, and check the integrated weight against the Laurent coefficient.

The test uses the supplied interpolation, with no fitted power or detuning tolerance. It requires a vanishing density and an exact zero of the compensated denominator. A nonzero residual indistinguishable from roundoff raises an error. Contributions requiring numerical integration or rounded noninteger powers must cancel separately, as for reflection-related panels. Matching the level to a rounded quadrature result cannot establish an exact threshold pole. Verify that the node is physical, especially for noisy or rounded input. Logarithmically modified input onsets at the zero, embedded matrix zeros and rank-deficient matrix jumps require separate analysis. The fixed-grid `decompose` cannot represent a singular scalar node and rejects a zero even if the grid skips it.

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

For measured solver data, `G0.self_energy(G)` evaluates the inverse difference with cancellation diagnostics. For the result `sigma`, `attainable_digits(sigma.cancellation[j])` estimates the decimal digits retained at sample `j` for binary64 inputs. `G0.inverse() - G.inverse()` on sampled objects first rounds the two arrays independently. Neither operation performs analytic continuation. A finite list of Matsubara samples cannot determine the discrete spectral lines. See [solver tables](../examples/sampled/) and [data exchange](exchange.md).

## High-frequency checks

`F.high_frequency(n)` returns $[a,b,M_0,\ldots,M_{n-1}]$ from the spectra without fitting (default $n=2$). A pure spectral inverse needs two extra moments, up to order 32. Inversion requires an invertible leading coefficient and at most linear growth of the result. Scalar composition requires a nonzero linear term in the argument.

At $z=10^{12}i$ adding a bath tail of order $1/z$ to $z$ loses the entire tail. To separate it from the affine terms, let $F,Q$ be the transforms of $(E-c)\thinspace dA(E)$ and $(E-c)^2\thinspace dA(E)$. For any real $c$ and $B=M_0^{-1}$,

$$
G^{-1}=zB-BM_1B-B(Q-FG^{-1}F)B.
$$

For $d$ orbitals, including $d=1$, the code centers the integrands at $c=\mathrm{Re}\thinspace\mathrm{tr}(BM_1)/d$. In `z - ed - G.inverse()` and `q - ed - H(q).inverse()` it evaluates the remainder in parentheses and its divided differences separately, allowing the affine terms and their slopes to cancel first.

For a narrow displaced spectrum `high_frequency` inverts the series about the midpoint of the spectral range, then translates back to powers of $1/z$. Two distinguishable lines of weight $1/2$ at $c\pm\delta$ give $z-c-G^{-1}=\delta^2/(z-c)$ even if $c^2+\delta^2$ rounds to $c^2$. A mass error changes the inverse slope: check normalization before interpreting a growing hybridization. See the [Dyson diagnostics](dyson.md).
