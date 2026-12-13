# Spectra and dispersion relations

## From transitions to a spectral measure

What must be known to determine a retarded propagator? In thermal equilibrium let $K=H-\mu N$ have eigenstates $|m\rangle$ and eigenvalues $K_m$, and set $p_m=e^{-\beta K_m}/\sum_n e^{-\beta K_n}$. For annihilation operators $d_i$ in an orthonormal basis, define $u_i^{mn}=\langle m|d_i|n\rangle$. Inserting a complete set in the fermionic anticommutator gives

$$
G^R_{ij}(t)=-i\theta(t)\langle\lbrace d_i(t),d_j^\dagger\rbrace\rangle,\qquad
A_{ij}(E)=\sum_{mn}(p_m+p_n)u_i^{mn}u_j^{mn*}
\delta(E-K_n+K_m).
$$

Each transition contributes a positive semidefinite outer product. For an orbital superposition $v$ its weight is $(p_m+p_n)|v^\dagger u^{mn}|^2$. The diagonals are nonnegative; an off-diagonal element can have either sign or a phase. Summing over transitions gives $M_0=I$. Weighting by one power of energy instead gives

$$
(M_1)_{ij}=\langle\lbrace [d_i,K],d_j^\dagger\rbrace\rangle .
$$

This is an independent normalization and energy-origin check. For a single Hubbard orbital with onsite energy $\epsilon_d$ and interaction $Un_\uparrow n_\downarrow$, the diagonal first moment is $\epsilon_d-\mu+U\langle n_{\bar\sigma}\rangle$. Using $H$ instead of $K$ would shift it by $\mu$. For a commutator replace the sum of probabilities by $p_m-p_n$; the positivity argument on the full axis no longer holds.

Multiplying a fermionic line at $E=K_n-K_m$ by $f(E,T)$ replaces $p_m+p_n$ by $p_n$. Thus the occupation counts the occupied initial states of a removal experiment. No extra Fermi factor belongs in the **retarded** spectrum. In the thermodynamic limit some transitions form a continuum, while isolated bound states can persist.

## Poles, continua and moments

For a single representation use `Spectrum.from_poles(poles)` or `Spectrum.from_density(energy, density, interpolation=Interpolation.linear)`. For a diagonal retarded function, `Spectrum.from_imaginary_part(energy, imaginary, interpolation=Interpolation.linear)` converts the signed imaginary part to $A=-\mathrm{Im}\thinspace G^R/\pi$. This presumes a real spectral measure; it does not recover complex off-diagonal weights, an unmeasured pole or a static constant. In C++ use `Spectrum::from_density` and so on. Real and complex density vectors are accepted by `Spectrum` and `hilbert`. Real-only table inputs, including `suppression` and `spectral_distance`, reject nonzero imaginary components.

For a retarded one-particle Green function use the Fourier convention $e^{+i\omega t}$ and approach the real axis from above. In `s = Spectrum(energy, density, poles)`, the first two arguments specify the regular part $A_c$. Each `Pole(e,w)` represents a discrete transition with energy $e$ and integrated weight $w$. Either contribution may be empty. The result `s(z)` is

$$
G(z)=\sum_j\frac{w_j}{z-e_j}+
\int_a^b\frac{A_c(E)}{z-E}\thinspace dE .
$$

For a diagonal equilibrium fermion $A=-\mathrm{Im}\thinspace G^R/\pi$. For a mixed pair of operators the spectral density can be complex. Then the imaginary part of a single matrix element does not determine its spectral density. Use the full matrix discontinuity.

The vectors `grid`, `density`, `poles` are available as properties in Python and const accessors in C++. The mesh is finite and strictly increasing. At least two points are required for a continuum. By default Zeleno joins adjacent densities by straight lines. `s.continuum(E)` returns the interpolated regular part, zero outside $[a,b]$. A pole on this interval is additional weight. Subtract a pole already included in the continuum before declaring it separately.

`s.moment(n)` returns

$$
M_n=\sum_j w_j e_j^n+\int_a^b E^n A_c(E)\thinspace dE,\qquad
G(z)=\sum_{n=0}^{\infty}\frac{M_n}{z^{n+1}} .
$$

The expansion converges outside a circle enclosing the support. Orders 0 through 32 are supported. Each polynomial interval is integrated analytically. For example, on a linear panel of length $h$ the zeroth moment is $h(A_l+A_r)/2$; the first is $h[(2E_l+E_r)A_l+(E_l+2E_r)A_r]/6$.
Large powers can overflow: express energies in bandwidth units first. A vanishing total weight can be correct for a cross correlator.

### A missing half of the sum rule

In the [mixed spectrum](../examples/mixed-spectrum/) a triangle of height $1/4$ on $[-2,2]$ integrates to $1/2$. At zero temperature its occupied area is $1/4$. Compare three interpretations of the same table:

| Treatment | Total mass | $M_1$ | Occupation |
|---|---:|---:|---:|
| Take the table alone | 0.5 | 0 | 0.25 |
| Double every density | 1 | 0 | 0.50 |
| Add known masses 0.2 at $-3$ and 0.3 at $+3$ | 1 | 0.3 | 0.45 |

Both proposed completions satisfy unit normalization. Only the last has the measured first moment and filling. Conversely, a mass deficit alone does not determine the positions or number of missing lines. Check independent moments before imposing the [positivity and moment constraints](../examples/reconstruction/).

## Disconnected bands and subgap states

Give each band its own grid whenever interpolation across the intervening energy range would be unphysical. For example, take two flat host bands with a hard gap of width two. Put a line of weight 0.1 at each of $E=\pm0.25$:

```python
import zeleno as z

s = z.Spectrum.from_bands(
    [z.Band([-2,-1], [.4,.4]), z.Band([1,2], [.4,.4])],
    [z.Pole(-.25,.1), z.Pole(.25,.1)])
print(s.continuum_gaps())   # [(-1, 1)]
print(s.gaps())             # [(-1, -.25), (-.25, .25), (.25, 1)]
print(s.continuum(.25), s.weight(-1,1))   # 0j, (0.2+0j)
print(s.moment(0), s.occupation(0))        # (1+0j), (0.5+0j)
```

```cpp
#include <zeleno/spectrum.hpp>
#include <iostream>

int main() {
  const auto s = zeleno::Spectrum::from_bands(
    {{{-2,-1},{.4,.4}}, {{1,2},{.4,.4}}}, {{-.25,.1},{.25,.1}});
  std::cout << s.weight(-1,1) << ' ' << s.occupation(0.) << '\n';
}
```

A single four-knot table would fill the gap, raising the mass to 1.8 and the occupation to 0.9. A [finite impurity band](../examples/impurity-band/) instead requires additional bands inside the parent gap. Each retains its width even if no point of the output mesh lies inside it.

### Support and interval conventions

`bands` lists the original components. Each `Band` holds `grid`, `density`, `interpolation`, `left_power`, `right_power`, `left_log`, `right_log` and `window`. The direct spectrum accessors `grid` and `density` require a single full regular table or a pole-only spectrum. They raise for several bands, nontrivial powers, logarithms or clipped windows. The interpolation method is specified per band. Overlapping densities add.

- `continuum_support()` merges closed intervals of nonzero panels. Two successive zero prefactors leave an empty panel; one isolated zero does not split a band. `support()` also includes nonzero poles as point intervals.
- `continuum_gaps()` and `gaps()` give the bounded open intervals between the corresponding connected components. Touching bands leave no gap. These operations use the declared components, with no density threshold or tolerance. For positive measures this gives the spectral support; for signed sums it can overestimate support where components cancel. `suppression` instead tests a threshold on a supplied table.
- `weight(a,b)` integrates the full measure on $[a,b)$. `continuum_weight(a,b)` and `pole_weight(a,b)` separate the two parts. `poles_in(a,b)` returns the actual lines in input order. The half-open convention counts a boundary pole once when adjoining bins are added. Infinite interval bounds are allowed.
- `restrict(a,b)` returns another measure. Apply `moment(n)` or `occupation(T)` to it for interval integrals. Clipping changes the active `window`, retaining the original knots, cubic slopes, edge origins and logarithm scales. An isolated end of a band retains its one-sided density; where bands end and start together `continuum` uses the mean of the one-sided limits. The value at an endpoint has no effect on a continuum integral.

### Combining and displaying components

Use `s + t` to concatenate components, `c * s` to scale all weights, `shifted(c)` to translate every energy by a real constant and `reflected()` to replace $E$ by $-E$ without conjugation. A general complex multiplier on a Steffen interpolant can produce two bands, preserving the original real and imaginary interpolants separately. Use `Spectrum.from_bands([s.bands[i]])` to isolate one band. `only_poles()` and `without_poles()` split the entire measure.

`merge_poles()` sorts energies, adds exactly coincident residues and drops zero sums. With a nonnegative absolute `tolerance`, each group extends from its lowest energy to that energy plus the tolerance. The result places the sum at the lowest energy, preserving mass but generally changing higher moments. No merging occurs on addition.

For a plot use `s.only_poles().broadened(E, eta)` or `s.restrict(a,b).broadened(E, eta)`. This evaluates the normalized Lorentzian convolution of the chosen measure with half width $\eta>0$. It uses the difference of the two analytic continuations divided by $2\pi i$, retaining complex anomalous weights. The [heterostructure](../examples/heterostructure/) illustrates how the plotted density can be nonzero in an exact gap. Use `broaden` on the selected scalar pole list for other line shapes.

### Factoring out the thresholds

On the original grid $[a,b]$ of width $W=b-a$, `Band(energy, density, left_power=p, right_power=q, left_log=m, right_log=n)` represents

$$
A(E)=(E-a)^p(b-E)^q
\left[\log\frac{W}{E-a}\right]^m
\left[\log\frac{W}{b-E}\right]^n f(E).
$$

Supply **finite samples of the prefactor** $f$ in `density`, including the two endpoints. For a normalized fermion its units are energy to the power $-1-p-q$. The real powers satisfy $p,q>-1$. Each logarithm order is 0, 1 or 2. All four default to zero. `MatrixBand` uses the same nonnegative scalar factors with a matrix prefactor.

For the [BCS chain](../examples/bcs-chain/) both powers are $-1/2$. For a flat normal-state density $\rho_0$, the positive-energy BCS continuum on a finite window instead has $p=-1/2$, $q=0$ and $f(E)=\rho_0 E/\sqrt{E+\Delta}$. Specify the outer cutoff or the missing high-energy contribution separately.

Each logarithm vanishes linearly at the **opposite** edge. The net algebraic powers at the left and right ends are therefore $p+n$ and $q+m$. A positive net power wins over any logarithm. A zero prefactor at the endpoint also removes the divergence because the interpolant then vanishes at least linearly. Point evaluation at a divergent edge raises an exception. To represent two divergent ends of a band, add separate terms or split it into pieces.

For nonzero powers or logarithm orders Zeleno integrates each panel by double-exponential quadrature, retaining distances to both endpoints separately. Near an interior real frequency it subtracts the edge factor locally, integrates the resulting polynomial Cauchy term analytically and integrates the regular remainder numerically. Close to an inverse-square-root threshold without logarithms the analytic term includes the singular factor itself. This keeps the finite principal value accurate even when the imaginary part is much larger. A nonzero net jump gives a logarithmic divergence. These integrals have quadrature and roundoff errors in addition to the error of interpolating $f$. Compare meshes, especially when locating a root near a threshold.

### Van Hove singularities

A stationary point of the dispersion can give a large density without any discrete spectral weight. Choose the representation using the local form of the DOS. For an interior power law, split the band at the critical energy $E_v$ and put the appropriate power on each facing edge. For a finite background plus a one-sided square-root cusp, add a separate band with power $+1/2$ on the appropriate side. Linear interpolation across a cusp loses the singular slope.

A two-dimensional quadratic saddle gives a logarithm in the **input density**. Split at $E_v$, use `right_log=1` below it and `left_log=1` above it. The grids and widths on either side need not match. To set a physical scale $\Lambda$ independent of either width use

$$
f(E)\log\frac{\Lambda}{|E-E_v|}
=f(E)\log\frac{W}{|E-E_v|}+f(E)\log\frac{\Lambda}{W}.
$$

The second term is a regular band on the same grid. For the [nearest-neighbor square lattice](../examples/square-bath/), $\Lambda=4D$ and $f(0)=2/(\pi^2D)$. The following C++ program uses just this leading term in a window $|E|<0.01D$, with $D=1$. The full calculation interpolates the energy dependence of $f$. The [product-of-cosines reduction](../examples/square-saddle/) checks the bare DOS independently.

```cpp
#include <zeleno/spectrum.hpp>
#include <iostream>

int main() {
  const double c = 2/(zeleno::pi*zeleno::pi);
  zeleno::Band saddle({0,1},{c,c});
  saddle.left_log = 1;
  const double b = c*std::log(4.);
  const auto right = zeleno::Spectrum::from_bands({saddle,{{0,1},{b,b}}});
  const auto peak = (right + right.reflected()).restrict(-.01,.01);
  std::cout << peak.continuum(1e-8) << ' ' << peak.moment(0) << '\n';
}
```

For a pure logarithm or its square one can check the transform on a unit interval:

$$
\int_0^1\frac{\log^m(1/t)}{z-t}\thinspace dt
=m!\thinspace\mathrm{Li}_{m+1}(1/z),\qquad
\int_0^1 t^k\log^m(1/t)\thinspace dt=\frac{m!}{(k+1)^{m+1}}.
$$

The second identity follows by setting $t=e^{-u}$. Expanding the first integral for $|z|>1$ then gives the polylogarithm, continued from the chosen half-plane. Near the singular edge Zeleno uses the inversion identity for the dilogarithm or trilogarithm and a convergent series in the scaled distance from the edge. For adjacent bands the large common logarithmic terms enter the same compensated sum. For example, the transform of $C\log(1/|E|)$ on $[-1,1]$ has real limits $\pm C\pi^2/2$ at $0^\pm$. Capping the peak can smooth away this step. Products with algebraic powers or with a second logarithm on the opposite edge use the general quadrature.

An interval test distinguishes the singularities. Write $W(h)$ for the mass within $h$ of $E_v$. One inverse-root edge $C/\sqrt{|E-E_v|}$ contributes $2C\sqrt h$. A two-sided logarithm $C\log(\Lambda/|E-E_v|)$ contributes $2Ch[1+\log(\Lambda/h)]$. Both go to zero, whereas a pole contributes its full weight for every $h>0$. Use `weight(Ev-h,Ev+h)` on the unbroadened measure. With finite Lorentzian resolution the height at the critical energy scales respectively as $\eta^{-1/2}$, $\log(1/\eta)$ in fixed energy units, and $1/\eta$.

## Choosing the interpolant

Pass `interpolation=Interpolation.steffen` to `Spectrum`, `hilbert` or `kramers_kronig` to select a continuously differentiable cubic through at least three knots. In C++ use `Interpolation::steffen` after the pole list, complex argument or static constant, respectively. The default is `Interpolation.linear` in Python and `Interpolation::linear` in C++. The spectrum retains its choice in `interpolation` and uses it for **all** integrals and transforms.

Let $h_i=E_{i+1}-E_i$ and $s_i=(A_{i+1}-A_i)/h_i$. At an interior knot form

$$
p_i=\frac{h_i s_{i-1}+h_{i-1}s_i}{h_i+h_{i-1}} .
$$

If adjacent slopes differ in sign or either vanishes, set the derivative to zero. Otherwise retain the sign of $p_i$ and limit its magnitude to twice the smaller secant magnitude. At the two outer endpoints take the adjacent secant. The cubic on each interval matches the two densities and their derivatives. This prescription follows M. Steffen, [Astronomy and Astrophysics **239**, 443 (1990)](https://ui.adsabs.harvard.edu/abs/1990A%26A...239..443S/abstract).

The interpolant cannot overshoot either end of a monotone segment. It can change the total weight relative to a linear interpolant. Compare moments and refine the mesh before choosing a representation. Real and imaginary components are treated separately; applying this nonlinear prescription to individual matrix entries does not in general preserve positive semidefiniteness or covariance under a basis rotation.

## Matrix spectral measures

With Eigen, `MatrixSpectrum(energy, density, poles)` accepts a common grid, one complex $d\times d$ density matrix per knot and a list of `MatrixPole(energy, weight)` objects with $d\times d$ integrated weights. Either list of matrices can be empty, but at least one matrix is required to determine `dimension`. A matrix spectrum uses linear interpolation. A convex combination of positive semidefinite matrices is positive semidefinite, and interpolation commutes with the change of basis $A\mapsto U A U^\dagger$.

The constructor accepts general correlators. For a canonical fermionic propagator, the weights and densities should be Hermitian positive semidefinite and $M_0=I_d$. The bath calculation checks these conditions. At an interior frequency away from a discrete pole, the spectral density is `damping(s(w))/pi`, including the complex off-diagonal entries.

`MatrixSpectrum.from_bands` accepts `MatrixBand` components with independent meshes and scalar edge factors multiplying linearly interpolated matrices. Supply `dimension=d` to create an empty measure. All support, interval, arithmetic and broadening operations above apply in the common basis. For a full particle-then-hole spinor, `particle_hole()` reflects the energies, transposes the weights and exchanges particle and hole blocks. `nambu_rotated(phase)` applies `nambu_rotate` to each weight. See [Nambu sum rules](../examples/matrix-subgap/) for an explicit sign check.

`s(z)`, `continuum`, `moment`, `moment_about`, `occupation` and `imaginary_time` return matrices with the scalar conventions. In particular, if $G_{ij}$ pairs $d_i$ with $d_j^\dagger$, the occupation matrix has entries $\langle d_j^\dagger d_i\rangle$. Absolute thermal integration tolerances apply per entry. `s.element(i,j)` returns a scalar `Spectrum` for zero-based indices $i,j$.

For a retarded matrix the discontinuity reads

$$
A_{ij}(\omega)=\frac{G^R_{ji}(\omega)^*-G^R_{ij}(\omega)}{2\pi i}.
$$

An imaginary off-diagonal density can therefore come from a **real** antisymmetric part of the propagator. In the [two-orbital causality check](../examples/matrix/) the off-diagonal entries $2,-2$ produce $A_{01}=2i/\pi$ despite having zero imaginary parts. For a positive two-by-two matrix one must have $|A_{01}|^2\le A_{00}A_{11}$. Check the eigenvalues for larger matrices; nonnegative two-by-two principal minors alone are insufficient.

## Occupation and the zero-temperature limit

`s.occupation(temperature, atol=1e-11)` includes discrete weights and interpolated density multiplied by `fermi(energy, temperature)`. For a spin-resolved spectrum,

$$
n_\sigma=\int A_\sigma(E)f(E)\thinspace dE,\qquad
f(E)=\frac{1}{e^{E/T}+1}.
$$

At $T=0$ the continuum is integrated up to zero, analytically for regular bands. A pole at zero contributes half its weight. This convention is the fixed-chemical-potential thermal limit. A different preparation of a degenerate ground state may require other occupations.

For finite temperature we evaluate the exponential with nonpositive argument and split panels around the Fermi level. Regular bands use an adaptive seven-point Gauss and fifteen-point Kronrod pair; bands with edge powers or logarithms use the double-exponential rule. Quadrature uses a local coordinate on each piece, so a narrow line far from zero retains its area. `atol` sets the absolute error budget for quadrature differences. The edge rule also allows a relative roundoff term. These estimates do not bound interpolation error or missing spectral weight. Nonconvergence raises an exception.

## Hilbert transform

`hilbert(energy, density, z)` evaluates the continuum term above. The same energy grid need not be used for the arguments $z$. For a linear panel $A(E)=A_l+m(E-a)$ the exact integral is

$$
\int_a^b\frac{A(E)}{z-E}\thinspace dE
= [A_l+m(z-a)]\left[\log(z-a)-\log(z-b)\right]-m(b-a).
$$

The logarithms use the principal branch. The phase difference is evaluated as the argument of $(z-a)\overline{(z-b)}$ for panel endpoints $a,b$, retaining a small imaginary part even when both phases are near $\pi$. A real argument means $z=\omega+i0^+$, giving the principal value minus $i\pi A(\omega)$ at continuity points. At a shared knot the divergent logarithms from the neighboring panels cancel. At an outer endpoint with a nonzero limiting density the logarithmic divergence is physical and evaluation raises an exception. Evaluation exactly on a discrete pole also raises an exception. Choose finite $\eta>0$ only when $G(\omega+i\eta)$ is the desired quantity.

Far from a panel, the logarithmic expression loses precision by subtraction. Zeleno instead expands around the midpoint for distances greater than twice the half-width. The resulting geometric series has ratio in magnitude below $1/2$ before grouping even and odd powers. Compensated summation reduces loss of small contributions between panels. This treats highly unequal spacings without assuming reflection symmetry. Evaluating $M$ frequencies on $N$ panels takes order $MN$ operations.

## Energy-weighted transforms

`s.weighted(z, order)` multiplies the full spectral measure, including pole weights, by $E^n$ for $n=0,1,2$ before transformation. The standalone `hilbert` also accepts `order` after `interpolation`. In a lattice problem with a local self-energy the argument is often $z=\omega+\mu-\Sigma^R(\omega)$ and the input density is the noninteracting density of states.

$$
H_n(z)=\int\frac{E^n A(E)}{z-E}\thinspace dE,\qquad
H_1(z)=zH_0(z)-M_0=\frac{M_1+H_2(z)}{z}.
$$

The second expression for $H_1$ applies for $z\ne 0$. It is numerically preferable at large frequencies, especially for a centered band with $M_1=0$. Zeleno uses this form beyond twice the support radius and otherwise integrates the weighted polynomial directly. For a polynomial $P(E)=E^n A_c(E)$, the singular term is $P(z)$ times the difference of logarithms. The remaining integrand $[P(E)-P(z)]/(z-E)$ is a polynomial of degree at most four. The power is applied after interpolation: interpolating samples of $E^n A(E)$ instead would describe a different measure.

`s.moment_about(n, origin)` and `s.weighted_about(z, order, origin)` replace $E^n$ by $(E-c)^n$ for real `origin` $c$, with the same order limits. Only the numerator changes. The denominator remains $z-E$ and the mesh retains its original spacings. This avoids subtracting large raw moments to find the variance of a narrow band far from zero.

## High-frequency series and its error

For a known compact spectrum, `s.tail(z, terms)` returns a `TailEstimate` with `value` and `truncation_bound`. Choose $1\le N\le33$ terms and $|z|>R$, where $R$ encloses all active band windows and nonzero poles. Expanding $1/(z-E)$ as a finite geometric sum gives

$$
\left|G(z)-\sum_{k=0}^{N-1}\frac{M_k}{z^{k+1}}\right|
\leq\frac{B}{|z|-R}\left(\frac{R}{|z|}\right)^N .
$$

Here $B$ bounds the total absolute weight. Zeleno sums absolute pole weights and, on each interval, integrates a bound on the magnitude of the density. It uses the larger absolute endpoint of each prefactor component separately, multiplied by the edge factors. The series is evaluated using energies scaled by $R$. At zero radius it is exact already with one term. The bound concerns series truncation alone. It does not account for quadrature, roundoff, statistical noise, inaccurate moments or spectral weight missing from the input.

## Kramers–Kronig reconstruction

`kramers_kronig(energy, imaginary, omega, constant=0)` takes a **signed imaginary part** $S$, a sequence of target frequencies, and a real high-frequency constant. Each returned value is

$$
\mathrm{Re}\thinspace F^R(\omega)=F_\infty+
\frac{1}{\pi}\mathrm{PV}\int_a^b\frac{S(E)}{E-\omega}\thinspace dE .
$$

For a diagonal propagator use $S=-\pi A$. For a scalar hybridization stored as $\Gamma=-\mathrm{Im}\thinspace\Delta^R$, use $S=-\Gamma$. For a self-energy the constant can be the Hartree contribution. Missing high-energy tails or undisclosed poles change this reconstruction, even at low frequencies.

```python
import numpy as np
import zeleno as z

re = z.kramers_kronig([-1, 0, 2], [0, -np.pi, 0], [0])
print(re[0])  # -log(2)
```

At a nonzero endpoint the physical hard-cut transform diverges. For comparison with NRG Ljubljana, `endpoint=KKEndpoint.subtracted` evaluates the integral at each outer knot $e$ with $S(E)$ replaced by $S(E)-S(e)$. The static term stays in place. Interior and exterior arguments are unaffected. This finite diagnostic is not the physical limit from inside the band. The default is `KKEndpoint.physical`.

### Does a small omitted tail matter near zero?

If the missing density lies entirely at $|E|\ge D$ and has finite absolute weight $W$, its effect at $|\omega|<D$ obeys

$$
|\delta G(\omega)|\le \frac{W}{D-|\omega|},\qquad
\delta G(0)=-\int_{\rm out}\frac{A(E)}{E}\thinspace dE,\qquad
\delta G'(0)=-\int_{\rm out}\frac{A(E)}{E^2}\thinspace dE.
$$

Even tails cancel in the value at zero but **add** in the slope. For the [inverse-square completion](../examples/spectral-tail/) $D=1$ and $A_{\rm out}=1/(4E^2)$: $\delta G(0)=0$ yet $\delta G'(0)=-1/6$. A KK check at the symmetry point can pass even when a derivative inferred from nearby frequencies is biased. Repeat the analysis with a physically motivated exterior and retain the shift as a sensitivity to that assumption.

## Completing the spectrum outside a table

For multiple bands the exterior starts at the outermost active window endpoints. They must straddle zero. Completion leaves internal gaps intact and adds each exterior only once.

`completed_transform(spectrum, z, coefficients, constant=0)` takes a `Spectrum` whose grid spans zero, $a<0<b$. It adds a static term $F_0$ and the Cauchy transform of a specified exterior **density**:

$$
A_{\mathrm{out}}(E)=\sum_{n=0}^{p} c_n E^{-n},\qquad
E<a\ \text{or}\ E>b,\qquad 0\le p\le 16 .
$$

Pass `[c0, c1, ..., cp]` including zeros. Use the signed energy, not its magnitude. For example, for damping $\Gamma(E)=0.3+0.4/E^2$ outside the measured interval use `[0.3/pi, 0, 0.4/pi]` and supply $\Gamma/\pi$ inside. Let $G_s$ denote the transform of the original spectrum, including each explicit pole once, and $D=(-\infty,a)\cup(b,\infty)$. The result gives

$$
\mathrm{value}=F_0+G_s(z)+\mathrm{exterior},\qquad
\mathrm{exterior}=\int_D
\frac{A_{\mathrm{out}}(E)}{z-E}\thinspace dE .
$$

Real arguments use the retarded rim. A constant exterior uses a symmetric cutoff at infinity. Equivalently, integrate the constant over the full line, giving $-i\pi c_0$ in the upper half-plane and $+i\pi c_0$ below, then subtract its integral over the table. The static term is distinct from this damping. For a finite-mass positive spectral measure both $c_0$ and $c_1$ must vanish.

For $n\ge 1$ each exterior side beginning at $e=a$ or $b$ contributes $\mathrm{sgn}(e)c_n e^{-n}J_n(z/e)$. Substituting $u=e/E$ gives

$$
J_n(q)=\int_0^1\frac{u^{n-1}}{qu-1}\thinspace du,\qquad
J_1(q)=\frac{\log(1-q)}{q},\qquad
J_{n+1}(q)=\frac{J_n(q)+1/n}{q}.
$$

Near zero we sum $J_n(q)=-\sum_{k\ge0}q^k/(n+k)$ instead. At a continuous join the two logarithms cancel before evaluation. When the common density there is nonzero only `value` exists; `exterior` is absent. A density jump gives a logarithmic divergence at the join and raises an exception. Matching is tested to $32\epsilon$ times the larger endpoint magnitude.

With Eigen, `matrix_completed_transform` accepts a `MatrixSpectrum`, coefficient matrices and an optional constant matrix. The integral acts on each complex entry. The Python results are `CompletedTransform` and `MatrixCompletedTransform`; C++ uses `CompletedTransform<Complex>` and `CompletedTransform<Matrix>`. For a physical equilibrium fermion check positivity of the **whole** spectral matrix, including the exterior, and Hermiticity of the static term. The routines impose a dispersion relation for the specified data; they do not infer missing coefficients or guarantee positivity.

The coefficients are not moments in a series for $G(z)$. The original `Spectrum`, its compact moments and its thermal integrals are unchanged. In C++ include `<zeleno/completion.hpp>` or `<zeleno/matrix_spectrum.hpp>`.

### Thermal integrals with exterior weight

Use `completed_occupation(s, temperature, coefficients)` or `completed_imaginary_time(s, tau, beta, coefficients)` for a fermion. `completed_boson_time(s, tau, beta, coefficients, static_weight=0)` uses the commutator kernel. Each accepts a final `atol=1e-11`. The corresponding `matrix_completed_occupation`, `matrix_completed_imaginary_time` and `matrix_completed_boson_time` take coefficient matrices, and the optional static bosonic weight is a matrix. These integrals require **finite absolute mass**, hence $c_0=c_1=0$. A constant exterior permitted in a symmetrically cut off dispersion integral would give a divergent occupation.

On each side with endpoint $e$, substitute $E=e/u$. After including the Jacobian the density becomes

$$
\frac{1}{|e|}\sum_{k=2}^{16} c_k(u/e)^{k-2},\qquad 0<u\le1 .
$$

In particular odd powers change sign between sides. The compact part includes any explicit poles once. For a fermion check that $-G(\beta^-)$ agrees with the completed occupation, and compare the endpoint sum with the **completed** mass.

In the [matrix thermal calculation](../examples/matrix-thermal/) only one normalized direction $v=(1,i)^T/\sqrt2$ has missing weight. With $P=vv^\dagger$, the deficit is $P/2$. At half filling the truncated occupation matrix is $I/2-P/4$, so $\langle d_1^\dagger d_0\rangle=i/8$ in zero-based notation. Completing the spectrum sets this apparent orbital coherence to zero. A scalar rescaling of the trace cannot remove it. In the bosonic part of the same calculation the exterior coefficient multiplies $1/E^3$; that odd sign is essential to obtain the nonzero midpoint contribution.

## Analytic band edges

`semicircle(z, D=1)` and `chain(z, D=1)` give the Hilbert transforms for normalized densities with half-bandwidth $D>0$:

$$
\rho_{\mathrm{sc}}(E)=\frac{2\sqrt{D^2-E^2}}{\pi D^2},\qquad
\rho_{\mathrm{1D}}(E)=\frac{1}{\pi\sqrt{D^2-E^2}} .
$$

Inside the band the chain has inverse square-root singularities at either end. Both densities vanish outside. With $r=\sqrt{z-D}\sqrt{z+D}$ chosen so $r\sim z$, the results are $2/(z+r)$ and $1/r$ respectively. The former avoids a subtraction for large $z$. The latter diverges at $z=\pm D$. These functions also provide independent checks of calculations using a tabulated density.

In C++ `band_root(z,D)` returns $r$. Below the lower edge $r$ must be **negative** on the real axis. Taking the principal square root of the product $z^2-D^2$ would instead make the chain propagator positive there. Check $z=-2D$ where $G_{\rm chain}=-1/(\sqrt3 D)$, and $z=0+i0^+$ where $G_{\rm chain}=-i/D$. The retarded branch must pass both checks.

### Integrable power laws

For a singular threshold use `PowerBand(edge, end, exponent, weight=1)` from `<zeleno/power_band.hpp>`. With $a$ the threshold, $b$ the opposite end and $t=(E-a)/(b-a)$, the density is

$$
A(E)=\frac{W(p+1)}{|b-a|}t^p,\qquad 0<t<1,\quad -1<p\le16.
$$

Either orientation is allowed. The total weight is $W$, which may be complex. For example `PowerBand(1,0,-.5)` diverges at the upper edge. Use `band.as_band()` inside `Spectrum.from_bands` to combine this power law with other continua and poles. It converts the specified mass to a constant prefactor without sampling the singularity.

`band.continuum(E)`, `band.moment(n)` through order 32, `band.occupation(T)` and `band.imaginary_time(tau,beta)` follow the scalar conventions. `band(z)` gives the dispersion integral, with the retarded limit on the real axis. At $z=a$ it is finite only for $p>0$, with value $-W(p+1)/[p(b-a)]$; at $z=b$ it diverges for nonzero weight. For thermal and dispersion integrals the final optional `atol` defaults to $10^{-11}$. Quadrature uses a power substitution or, near $p=-1$, $x=-\log t$. Near an interior pole it subtracts the analytic numerator at the pole. Close to a divergent edge it instead integrates the power on the half-line and subtracts the outside by a convergent expansion.

## Repeated dispersion integrals

For several bands `TransformPlan` caches independent full regular grids. It integrates clipped, algebraic and logarithmic bands directly and combines coincident endpoint terms before testing for a jump. `KramersKronigPlan(-pi*s)` accepts an entire real measure scaled to the signed imaginary part, including its lines. The optional endpoint subtraction requires regular bands at the requested boundary.

For a fixed scalar density on an irregular grid, including a Steffen interpolant, construct `plan = TransformPlan(spectrum)` once. Use `plan(z)` for one frequency, `plan.evaluate(z, workers=1)` for a sequence or `plan.evaluate_into(z, out, workers=1)` for preallocated buffers. In C++ include `<zeleno/batch.hpp>` and pass spans. In Python the direct buffers must be contiguous one-dimensional CPU NumPy arrays of type `complex128` and equal length. The output must be writable. Identical buffers are allowed, partial overlap is rejected. An exception during evaluation can leave a partly written output.

For a Kramers–Kronig calculation build `KramersKronigPlan(energy, imaginary, interpolation=Interpolation.linear, signed_poles=[])` from the **signed imaginary part**. A real pole residue $w$ enters `signed_poles` as mass $-\pi w$. Use `plan.evaluate(omega, constant=0, workers=1, endpoint=KKEndpoint.physical)`. The endpoint conventions are those of `kramers_kronig`. If you already have a spectral density, take the real part of `TransformPlan.evaluate` instead. The deprecated `TransformPlan.kk` requires a plan built from signed imaginary samples, not a density.

The plan stores a copy of the spectrum, panel shapes and 20 moments of each interval block about its center $c$. If its radius $r$ satisfies $r/|z-c|\le1/8$, the first 20 terms of the geometric expansion replace that block. For absolute spectral mass $V$ in the block the truncation error is bounded by

$$
\frac{V}{|z-c|-r}\left(\frac{r}{|z-c|}\right)^{20}.
$$

The bound excludes rounding and interpolation errors. The plan integrates the first two moments analytically and uses twelve paired Gauss–Legendre nodes for the rest, exact for these polynomials in exact arithmetic. Nearby panels retain their analytic logarithms. Discrete poles are summed directly; at extreme frequencies with unresolved total mass the plan combines the pole and continuum masses before evaluating the tail. For exceptionally small imaginary displacements in a gap it uses direct panel summation. See [numerical warnings](diagnostics.md).

The plan costs extra setup time and storage. Use the direct `Spectrum` as a reference, especially for cancellations. Workers partition output frequencies, retaining the order of each sum. Choose a positive worker count. Rebuild the plan when the spectrum changes.

## Broadening

`broaden(poles, omega, width, kernel)` returns the complex density $\sum_j w_j K(\omega,e_j)$. Use `Kernel.gaussian` (default), `Kernel.lorentzian` or `Kernel.log_gaussian` in Python; use `Kernel::gaussian` and so forth in C++.
Writing $u=(\omega-e)/b$, a Gaussian is $e^{-u^2}/(b\sqrt{\pi})$ and a Lorentzian is $1/[\pi b(1+u^2)]$. Here $b$ is an energy; the Gaussian standard deviation is $b/\sqrt{2}$.

For logarithmic broadening $b$ is dimensionless. On the same half-axis as the pole,

$$
K(\omega,e)=\frac{\exp[-(\log|\omega/e|/b)^2]}{b\sqrt{\pi}\thinspace|\omega|}.
$$

On the other half-axis the kernel vanishes. A zero-energy pole requires another prescription. These kernels integrate to one on their full domains, but a finite sampled mesh need not capture the full area. Broadening can shift moments and obscure nearby lines. Compare widths before interpreting a satellite.

### A line broadened in two different ways

For a real unit mass at $e$, evaluating $G(\omega+ib)=1/(\omega-e+ib)$ gives a Lorentzian exactly. For a complex weight $W=u+iv$, however,

$$
-\frac1\pi\mathrm{Im}\frac{W}{\omega-e+ib}
=\frac{ub-v(\omega-e)}{\pi[(\omega-e)^2+b^2]} .
$$

`broaden` returns the **complex density** $W K$. Its real part contains only the first term. For $W=i$, $e=0$ and $b=0.1$, the real part of this density vanishes everywhere, whereas the retarded expression at $\omega=0.1$ is $-5/\pi$. This dispersive contribution is essential for the [transient spectrum](../examples/quench/). For a diagonal equilibrium fermion with real residues the two prescriptions agree on the imaginary part, provided the same Lorentzian width is used.

For a Gaussian with the same numerical $b$ the maximum is $1/(b\sqrt\pi)$ and the half-width at half maximum is $b\sqrt{\log 2}$. The Lorentzian has maximum $1/(\pi b)$ and half-width $b$. Matching the area and matching the peak height therefore require different comparisons. The Lorentzian has no finite absolute first moment on the full line, even when the underlying discrete spectrum has moments of every order.
