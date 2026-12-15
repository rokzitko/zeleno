# Spectra and dispersion relations

## Lehmann representation and sum rules

In thermal equilibrium the statistical weights of the eigenstates $|m\rangle$ of $K=H-\mu N$ are $p_m=e^{-\beta K_m}/\sum_n e^{-\beta K_n}$, where $K_m$ are the corresponding eigenenergies. For annihilation operators $d_i$ in an orthonormal one-particle basis, the transition amplitudes are $u_i^{mn}=\langle m|d_i|n\rangle$. Insertion of a complete set of eigenstates in the fermionic anticommutator gives

$$
G^R_{ij}(t)=-i\theta(t)\langle\lbrace d_i(t),d_j^\dagger\rbrace\rangle,\qquad
A_{ij}(E)=\sum_{mn}(p_m+p_n)u_i^{mn}u_j^{mn*}
\delta(E-K_n+K_m).
$$

Each transition contributes a positive semidefinite outer product. For an orbital superposition $v$ its weight is $(p_m+p_n)|v^\dagger u^{mn}|^2$. The diagonals are nonnegative; an off-diagonal element can have either sign or a phase. Summing over transitions gives $M_0=I$. Weighting by one power of energy instead gives

$$
(M_1)_{ij}=\langle\lbrace [d_i,K],d_j^\dagger\rbrace\rangle .
$$

The zeroth moment tests the normalization, while the first moment also tests the choice of energy origin. For a single Hubbard orbital with onsite energy $\epsilon_d$ and interaction $Un_\uparrow n_\downarrow$, the diagonal first moment is $\epsilon_d-\mu+U\langle n_{\bar\sigma}\rangle$. Replacing $K$ by $H$ shifts it by $\mu$. In the commutator spectral function the statistical factor is $p_m-p_n$, so positivity on the entire real axis no longer follows.

At the transition energy $E=K_n-K_m$ the identity $f(E,T)(p_m+p_n)=p_n$ relates the fermionic spectral function to the removal spectrum. The Fermi factor thus enters the occupation integral, whereas the retarded spectrum contains the full anticommutator weight. In the thermodynamic limit a continuum of transitions may coexist with discrete bound states.

## Poles, continua and moments

A purely discrete spectrum is specified by `Spectrum.from_poles(poles)` and a tabulated continuum by `Spectrum.from_density(energy, density, interpolation=Interpolation.linear)`. For a diagonal retarded function `Spectrum.from_imaginary_part(energy, imaginary, interpolation=Interpolation.linear)` converts the signed imaginary part to $A=-\mathrm{Im}\thinspace G^R/\pi$. This inversion assumes a real spectral measure. It cannot determine complex off-diagonal weights, omitted poles or a real static term. The corresponding C++ names are scoped, e.g., `Spectrum::from_density`. Both `Spectrum` and `hilbert` accept real and complex densities. Routines defined for real tables, including `suppression` and `spectral_distance`, reject nonzero imaginary components.

We use the Fourier convention $e^{+i\omega t}$, with the retarded boundary value taken from the upper half-plane. In `s = Spectrum(energy, density, poles)`, the first two arguments specify the continuous part $A_c$. Each `Pole(e,w)` represents a discrete transition of energy $e$ and integrated weight $w$. Either contribution may be absent. The function `s(z)` evaluates

$$
G(z)=\sum_j\frac{w_j}{z-e_j}+
\int_a^b\frac{A_c(E)}{z-E}\thinspace dE .
$$

For a diagonal equilibrium fermion $A=-\mathrm{Im}\thinspace G^R/\pi$. For a mixed pair of operators the spectral density may be complex. It is then determined by the discontinuity of the full Green's function matrix, rather than by the imaginary part of an individual element.

For a single regular band, `grid` and `density` give the tabulated energies and densities. These arrays and the list `poles` are properties in Python and const accessors in C++. A continuum requires at least two finite, strictly increasing energies. The default interpolation is piecewise linear. `s.continuum(E)` gives the continuous contribution, extended by zero outside $[a,b]$. A pole in this interval contributes additional weight. A transition already included in a broadened density must be removed from that density if it is to be represented separately.

The moments `s.moment(n)` determine the high-frequency expansion:

$$
M_n=\sum_j w_j e_j^n+\int_a^b E^n A_c(E)\thinspace dE,\qquad
G(z)=\sum_{n=0}^{\infty}\frac{M_n}{z^{n+1}} .
$$

The expansion converges outside a circle enclosing the support. Orders 0 through 32 are supported. Each polynomial interval is integrated analytically. For example, on a linear panel of length $h$ the zeroth moment is $h(A_l+A_r)/2$; the first is $h[(2E_l+E_r)A_l+(E_l+2E_r)A_r]/6$.
Expressing energies in bandwidth units reduces the risk of overflow at high orders. A vanishing zeroth moment is compatible with a nonzero cross correlator.

### Contribution of bound states to the sum rules

In the [mixed spectrum](../examples/mixed-spectrum/) a triangle of height $1/4$ on $[-2,2]$ integrates to $1/2$. Its occupied weight at zero temperature is $1/4$. The following three spectra have the same continuum shape:

| Spectrum | Total weight | $M_1$ | Occupation |
|---|---:|---:|---:|
| Tabulated continuum | 0.5 | 0 | 0.25 |
| Continuum rescaled to unit weight | 1 | 0 | 0.50 |
| Continuum and poles of weights 0.2 at $-3$ and 0.3 at $+3$ | 1 | 0.3 | 0.45 |

Both completions satisfy the normalization sum rule, but only the last reproduces the specified first moment and filling. Conversely, a deficit in the zeroth moment determines neither the positions nor the number of missing poles. Independent information on the moments is therefore important in a [constrained reconstruction](../examples/reconstruction/).

![The cumulative weight increases continuously across the band and jumps at the two bound states. Its value at zero is the occupied weight.](figures/mixed-spectrum.png)

## Disconnected bands and subgap states

Separate energy meshes for disjoint bands exclude interpolation across a spectral gap. Consider two bands of constant density separated by a gap of width two, with two additional poles of weight $0.1$ each at $E=\pm0.25$:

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

Interpolation on a single four-point mesh would fill the gap, increasing the total weight to $1.8$ and the occupation to $0.9$. A [finite impurity band](../examples/impurity-band/) is represented by an additional continuum inside the host gap. Its width is independent of the sampling mesh used to evaluate the resulting Green's function.

### Support and interval conventions

`bands` lists the original components. Each `Band` holds `grid`, `density`, `interpolation`, `left_power`, `right_power`, `left_log`, `right_log` and `window`. The direct spectrum accessors `grid` and `density` require a single full regular table or a pole-only spectrum. They raise for several bands, nontrivial powers, logarithms or clipped windows. The interpolation method is specified per band. Overlapping densities add.

- `continuum_support()` merges closed intervals of nonzero panels. Two successive zero prefactors leave an empty panel; one isolated zero does not split a band. `support()` also includes nonzero poles as point intervals.
- `continuum_gaps()` and `gaps()` give the bounded open intervals between the corresponding connected components. Touching bands leave no gap. These operations use the declared components, with no density threshold or tolerance. For positive measures this gives the spectral support; for signed sums it can overestimate support where components cancel. `suppression` instead tests a threshold on a supplied table.
- `weight(a,b)` integrates the full measure on $[a,b)$. `continuum_weight(a,b)` and `pole_weight(a,b)` separate the two parts. `poles_in(a,b)` returns the actual lines in input order. The half-open convention counts a boundary pole once when adjoining bins are added. Infinite interval bounds are allowed.
- `restrict(a,b)` gives the measure restricted to the specified interval. Its `moment(n)` and `occupation(T)` are the corresponding partial moments and occupations. Restriction changes the active `window` but preserves the knots, cubic slopes, threshold energies and logarithmic scales. At an isolated band edge `continuum` gives the one-sided density; at the common edge of adjacent bands it gives the mean of the two limits. This convention does not affect continuum integrals.

### Superposition, reflection and broadening

The sum `s + t` contains the components of both spectra. The operations `c * s`, `shifted(c)` and `reflected()` multiply all weights by $c$, translate all energies by a real constant $c$ and replace $E$ by $-E$ without conjugation, respectively. A complex multiple of a Steffen interpolant may require two bands to preserve the original real and imaginary interpolants. `Spectrum.from_bands([s.bands[i]])` selects a single band; `only_poles()` and `without_poles()` separate the discrete and continuous parts.

`merge_poles()` sorts energies, adds exactly coincident residues and drops zero sums. With a nonnegative absolute `tolerance`, each group extends from its lowest energy to that energy plus the tolerance. The result places the sum at the lowest energy, preserving the total weight but generally changing higher moments. No merging occurs on addition.

The Lorentzian convolution of the discrete part or of a specified spectral interval is obtained from `s.only_poles().broadened(E, eta)` or `s.restrict(a,b).broadened(E, eta)`, respectively. The kernel is normalized and has half-width $\eta>0$. The difference of the two analytic continuations divided by $2\pi i$ retains complex anomalous weights. As illustrated by the [heterostructure](../examples/heterostructure/), the broadened density can be finite within a true gap. Other line shapes are available through `broaden` for a list of scalar poles.

### Algebraic and logarithmic thresholds

On the original grid $[a,b]$ of width $W=b-a$, `Band(energy, density, left_power=p, right_power=q, left_log=m, right_log=n)` represents

$$
A(E)=(E-a)^p(b-E)^q
\left[\log\frac{W}{E-a}\right]^m
\left[\log\frac{W}{b-E}\right]^n f(E).
$$

The entries of `density` are finite samples of the prefactor $f$, including its endpoint values. For a normalized fermionic spectrum $f$ has dimensions of energy to the power $-1-p-q$. The exponents satisfy $p,q>-1$ and the logarithm orders $m,n$ are independently 0, 1 or 2. All four default to zero. For `MatrixBand` the same nonnegative scalar factors multiply a matrix-valued prefactor.

There is one additional integrable case, used for the [inverse of a linear pseudogap](../examples/soft-zero/). Set `left_power=-1, left_log=-2` or `right_power=-1, right_log=-2`, leaving both opposite-edge parameters zero. At distance $d$ from the indicated edge of a band of original width $W$, this special pair means

$$
A(E)=\frac{f(E)}{d[1+\log(W/d)]^2},\qquad
\int_0^h\frac{dx}{x[1+\log(W/x)]^2}=\frac{1}{1+\log(W/h)}.
$$

The shift by one keeps the opposite endpoint finite. The substitution $u=1/[1+\log(W/d)]$ gives a regular integration measure $du$, even when the inverse map rounds $d$ to zero. Simply ending a mesh at the smallest positive floating-point number misses finite weight. This factor supports integration, Cauchy transforms and their derivatives inside smooth panels, restriction, reweighting and exchange. Continuum–continuum convolution with such a band is unsupported.

For the [BCS chain](../examples/bcs-chain/) both exponents are $-1/2$. For a flat normal-state DOS $\rho_0$, the positive-energy BCS continuum on a finite interval instead has $p=-1/2$, $q=0$ and $f(E)=\rho_0 E/\sqrt{E+\Delta}$. The outer cutoff or the contribution of the omitted high-energy states must be specified separately.

For nonnegative orders each logarithm vanishes linearly at the opposite edge. The effective algebraic exponents at the left and right edges are therefore $p+n$ and $q+m$. For a positive effective exponent the density vanishes even in the presence of a logarithmic factor. A zero of the prefactor at an endpoint also removes the divergence, since the interpolant then vanishes at least linearly. Evaluation at a divergent edge raises an exception. Logarithmic divergences at both ends of a band can be represented by a sum of contributions or by subdividing the band.

For nonzero exponents or logarithm orders, double-exponential quadrature retains the distances to the two endpoints separately. Near an interior real frequency, local subtraction of the edge factor separates a polynomial Cauchy integral, evaluated analytically, from a regular remainder, integrated numerically. Near a pure inverse-square-root threshold the analytic term includes the singular factor itself. This preserves the finite principal value even when the imaginary part is much larger. Mesh convergence is particularly important for roots close to a threshold, where the interpolation error in $f$ can dominate quadrature and roundoff errors.

A nonzero net jump in density produces a logarithmic divergence. At a join between bands with different edge factors, the same density may round differently on the two sides. The jump test allows $32\epsilon$ times the smaller of the two sums of absolute endpoint densities of factored bands, with $\epsilon$ the double-precision machine epsilon. The tolerance is zero when either side has only ordinary polynomial panels.

### Power-law singularities and pseudogaps

For an interior power law at $E_v$, end one band at $E_v$ and start the next there. Use `right_power` below $E_v$ and `left_power` above it. With finite nonzero prefactors and no logarithms, an exponent $-1<r<0$ gives an integrable divergence and $r>0$ gives a vanishing DOS. A pseudogap at the chemical potential leaves the two intervals of support connected.

The two exponents and amplitudes are independent. For instance, `Band([-1,0], [.25,.25], right_power=-.5)` and `Band([0,1], [.75,.75], left_power=.5)` each carry weight $1/2$, although the DOS diverges on approach to zero from below and vanishes from above. For an even DOS, `reflected()` constructs the other half from a single band. The [power-law example](../examples/power-law/) compares the two signs of $r$ at fixed total weight.

Powers and logarithms can occur at the same edge. On $[0,D]$, `left_power=r, left_log=1` gives the factor $E^r\log(D/E)$, which still vanishes at zero for any $r>0$. For a constant prefactor, a check of the weight follows from $E=D e^{-u}$:

$$
\int_0^D E^r\left[\log(D/E)\right]^m\thinspace dE
=\frac{D^{1+r}m!}{(1+r)^{m+1}},\qquad r>-1,\quad m=0,1,2.
$$

### Van Hove singularities

A stationary point of the dispersion can produce a divergent DOS without any discrete spectral weight. A one-sided square-root cusp on a finite background is the sum of a regular band and a band with exponent $+1/2$ on the appropriate side. Linear interpolation across the cusp would remove the singular slope.

A two-dimensional quadratic saddle point gives rise to a logarithmic divergence of the DOS. The two bands meeting at $E_v$ have `right_log=1` below $E_v$ and `left_log=1` above it. Their meshes and widths may differ. The physical logarithmic scale $\Lambda$ is independent of the width $W$ of either interval:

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

The integrated weight $W(h)$ within $h$ of $E_v$ distinguishes a divergent continuum from a discrete pole. A single edge $C/\sqrt{|E-E_v|}$ contributes $2C\sqrt h$, and a two-sided logarithm $C\log(\Lambda/|E-E_v|)$ contributes $2Ch[1+\log(\Lambda/h)]$. Both contributions vanish as $h\to0$, whereas a pole contributes its full residue for every $h>0$. `weight(Ev-h,Ev+h)` evaluates this integral before broadening. At finite Lorentzian resolution the respective peak heights scale as $\eta^{-1/2}$, $\log(1/\eta)$ in fixed energy units, and $1/\eta$.

## Linear and cubic interpolation

The default interpolation is linear (`Interpolation.linear` in Python, `Interpolation::linear` in C++). For at least three knots, `interpolation=Interpolation.steffen` selects a continuously differentiable piecewise cubic in `Spectrum`, `hilbert` and `kramers_kronig`. The C++ argument `Interpolation::steffen` follows the pole list, complex argument or static constant, respectively. The spectrum stores this choice in `interpolation` and uses the same interpolant in every integral and transform.

For $h_i=E_{i+1}-E_i$ and $s_i=(A_{i+1}-A_i)/h_i$, the weighted slope at an interior knot is

$$
p_i=\frac{h_i s_{i-1}+h_{i-1}s_i}{h_i+h_{i-1}} .
$$

The derivative vanishes if adjacent slopes differ in sign or either is zero. Otherwise it equals $p_i$ with its magnitude limited to twice the smaller of the two secant magnitudes. At the two outer endpoints the derivative equals the adjacent secant. The cubic on each interval matches both endpoint densities and derivatives. This prescription follows M. Steffen, [Astronomy and Astrophysics **239**, 443 (1990)](https://ui.adsabs.harvard.edu/abs/1990A%26A...239..443S/abstract).

The cubic interpolant remains between the endpoint values on a monotone segment, but its integral can differ from that of the linear interpolant. The dependence of the moments on mesh refinement measures the significance of this difference. The real and imaginary parts are interpolated separately. Elementwise application of this nonlinear prescription to matrices generally preserves neither positive semidefiniteness nor covariance under a change of basis.

## Matrix spectral measures

With Eigen, `MatrixSpectrum(energy, density, poles)` accepts a common grid, one complex $d\times d$ density matrix per knot and a list of `MatrixPole(energy, weight)` objects with $d\times d$ integrated weights. Either list of matrices can be empty, but at least one matrix is required to determine `dimension`. A matrix spectrum uses linear interpolation. A convex combination of positive semidefinite matrices is positive semidefinite, and interpolation commutes with the change of basis $A\mapsto U A U^\dagger$.

The constructor accepts general correlators. For a canonical fermionic propagator, the weights and densities should be Hermitian positive semidefinite and $M_0=I_d$. The bath calculation checks these conditions. At an interior frequency away from a discrete pole, the spectral density is `damping(s(w))/pi`, including the complex off-diagonal entries.

`MatrixSpectrum.from_bands` accepts `MatrixBand` components with independent meshes and scalar edge factors multiplying linearly interpolated matrices. An empty measure requires an explicit `dimension=d`. All support, interval, arithmetic and broadening operations above apply in the common basis. For a full particle-then-hole spinor, `particle_hole()` reflects the energies, transposes the weights and exchanges particle and hole blocks. `nambu_rotated(phase)` applies `nambu_rotate` to each weight. The [Nambu sum rules](../examples/matrix-subgap/) provide a check of the signs.

`s(z)`, `continuum`, `moment`, `moment_about`, `occupation` and `imaginary_time` return matrices with the scalar conventions. In particular, if $G_{ij}$ pairs $d_i$ with $d_j^\dagger$, the occupation matrix has entries $\langle d_j^\dagger d_i\rangle$. Absolute thermal integration tolerances apply per entry. `s.element(i,j)` returns a scalar `Spectrum` for zero-based indices $i,j$.

For a retarded matrix the discontinuity reads

$$
A_{ij}(\omega)=\frac{G^R_{ji}(\omega)^*-G^R_{ij}(\omega)}{2\pi i}.
$$

An imaginary off-diagonal density can therefore arise from a real antisymmetric part of the propagator. In the [two-orbital causality check](../examples/matrix/) the real entries $2,-2$ produce $A_{01}=2i/\pi$. Positivity of a two-by-two matrix requires $|A_{01}|^2\le A_{00}A_{11}$. In higher dimensions nonnegative two-by-two principal minors are insufficient; positivity requires all eigenvalues to be nonnegative.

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

The logarithms use the principal branch. The phase difference is evaluated as the argument of $(z-a)\overline{(z-b)}$ for panel endpoints $a,b$, retaining a small imaginary part even when both phases are near $\pi$. A real argument means $z=\omega+i0^+$, giving the principal value minus $i\pi A(\omega)$ at continuity points. At a shared knot the divergent logarithms from the neighboring panels cancel. At an outer endpoint with a nonzero limiting density the logarithmic divergence is physical and evaluation raises an exception. Evaluation exactly on a discrete pole also raises an exception. A finite $\eta>0$ gives $G(\omega+i\eta)$ rather than its boundary value.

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

For a compact spectrum, `s.tail(z, terms)` returns a `TailEstimate` with `value` and `truncation_bound`. The expansion requires $1\le N\le33$ terms and $|z|>R$, where $R$ encloses all active band windows and nonzero poles. Expanding $1/(z-E)$ as a finite geometric sum gives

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

For a diagonal propagator $S=-\pi A$, whereas for a scalar hybridization specified by $\Gamma=-\mathrm{Im}\thinspace\Delta^R$ the input is $S=-\Gamma$. For a self-energy the static term can contain the Hartree contribution. Omitted high-energy tails or discrete poles affect the reconstruction even at low frequencies.

```python
import numpy as np
import zeleno as z

re = z.kramers_kronig([-1, 0, 2], [0, -np.pi, 0], [0])
print(re[0])  # -log(2)
```

At a nonzero endpoint the physical hard-cut transform diverges. For comparison with NRG Ljubljana, `endpoint=KKEndpoint.subtracted` evaluates the integral at each outer knot $e$ with $S(E)$ replaced by $S(E)-S(e)$. The static term stays in place. Interior and exterior arguments are unaffected. This finite diagnostic is not the physical limit from inside the band. The default is `KKEndpoint.physical`.

### Low-frequency contribution of the omitted tails

If the missing density lies entirely at $|E|\ge D$ and has finite absolute weight $W$, its effect at $|\omega|<D$ obeys

$$
|\delta G(\omega)|\le \frac{W}{D-|\omega|},\qquad
\delta G(0)=-\int_{\rm out}\frac{A(E)}{E}\thinspace dE,\qquad
\delta G'(0)=-\int_{\rm out}\frac{A(E)}{E^2}\thinspace dE.
$$

For even tails the contributions at zero cancel, whereas their derivatives add. In the [inverse-square example](../examples/spectral-tail/) $D=1$ and $A_{\rm out}=1/(4E^2)$, so $\delta G(0)=0$ but $\delta G'(0)=-1/6$. Agreement at the symmetry point can thus coexist with a biased estimate of the slope. The change on adding a physically motivated high-energy tail measures the sensitivity to that assumption.

## Spectral density outside the tabulated interval

For multiple bands the exterior starts at the outermost active window endpoints. They must straddle zero. Completion leaves internal gaps intact and adds each exterior only once.

`completed_transform(spectrum, z, coefficients, constant=0)` takes a `Spectrum` whose grid spans zero, $a<0<b$. It adds a static term $F_0$ and the Cauchy transform of a specified exterior **density**:

$$
A_{\mathrm{out}}(E)=\sum_{n=0}^{p} c_n E^{-n},\qquad
E<a\ \text{or}\ E>b,\qquad 0\le p\le 16 .
$$

The coefficient list `[c0, c1, ..., cp]` includes zero coefficients. Odd inverse powers depend on the sign of the energy. For example, the damping $\Gamma(E)=0.3+0.4/E^2$ outside the measured interval corresponds to `[0.3/pi, 0, 0.4/pi]` with $\Gamma/\pi$ specified inside. With $G_s$ the transform of the original spectrum, including each explicit pole once, and $D=(-\infty,a)\cup(b,\infty)$, the result is

$$
\mathrm{value}=F_0+G_s(z)+\mathrm{exterior},\qquad
\mathrm{exterior}=\int_D
\frac{A_{\mathrm{out}}(E)}{z-E}\thinspace dE .
$$

A real argument selects the retarded boundary value. For a constant density outside the table the integral is defined with a symmetric cutoff at infinity. Its value is the integral of the constant over the full line, $-i\pi c_0$ in the upper half-plane and $+i\pi c_0$ below, less the integral over the tabulated interval. This damping is distinct from a real static term. For a positive spectral measure of finite weight both $c_0$ and $c_1$ must vanish.

For $n\ge 1$ each exterior side beginning at $e=a$ or $b$ contributes $\mathrm{sgn}(e)c_n e^{-n}J_n(z/e)$. Substituting $u=e/E$ gives

$$
J_n(q)=\int_0^1\frac{u^{n-1}}{qu-1}\thinspace du,\qquad
J_1(q)=\frac{\log(1-q)}{q},\qquad
J_{n+1}(q)=\frac{J_n(q)+1/n}{q}.
$$

Near zero we sum $J_n(q)=-\sum_{k\ge0}q^k/(n+k)$ instead. At a continuous join the two logarithms cancel before evaluation. When the common density there is nonzero only `value` exists; `exterior` is absent. A density jump gives a logarithmic divergence at the join and raises an exception. Matching is tested to $32\epsilon$ times the larger endpoint magnitude.

![Matching a constant density to inverse-square tails removes the divergence in the real part at the cutoff.](figures/spectral-tail.png)

With Eigen, `matrix_completed_transform` accepts a `MatrixSpectrum`, coefficient matrices and an optional constant matrix. The integral acts on each complex entry. The Python results are `CompletedTransform` and `MatrixCompletedTransform`; C++ uses `CompletedTransform<Complex>` and `CompletedTransform<Matrix>`. For a physical equilibrium fermion check positivity of the **whole** spectral matrix, including the exterior, and Hermiticity of the static term. The routines impose a dispersion relation for the specified data; they do not infer missing coefficients or guarantee positivity.

The coefficients are not moments in a series for $G(z)$. The original `Spectrum`, its compact moments and its thermal integrals are unchanged. In C++ include `<zeleno/completion.hpp>` or `<zeleno/matrix_spectrum.hpp>`.

### Thermal integrals with exterior weight

The fermionic integrals `completed_occupation(s, temperature, coefficients)` and `completed_imaginary_time(s, tau, beta, coefficients)` include the contributions of both high-energy tails. `completed_boson_time(s, tau, beta, coefficients, static_weight=0)` uses the commutator kernel. Each accepts a final `atol=1e-11`. The corresponding `matrix_completed_occupation`, `matrix_completed_imaginary_time` and `matrix_completed_boson_time` take coefficient matrices, and the optional static bosonic weight is a matrix. These integrals require an **absolutely integrable spectral density**, hence $c_0=c_1=0$. A constant exterior permitted in a symmetrically cut off dispersion integral would give a divergent occupation.

On each side of the table, with endpoint $e$, the substitution $E=e/u$ maps the tail to a finite interval. Including the Jacobian, the transformed density is

$$
\frac{1}{|e|}\sum_{k=2}^{16} c_k(u/e)^{k-2},\qquad 0<u\le1 .
$$

Odd powers thus change sign between the two sides. Explicit poles enter once through the compact part. For fermions the identity $-G(\beta^-)=n$ relates the endpoint value to the completed occupation, while the sum of the two negative endpoint values gives the total weight including both tails.

In the [matrix thermal calculation](../examples/matrix-thermal/) only one normalized direction $v=(1,i)^T/\sqrt2$ has missing weight. With $P=vv^\dagger$, the deficit is $P/2$. At half filling the truncated occupation matrix is $I/2-P/4$, so $\langle d_1^\dagger d_0\rangle=i/8$ in zero-based notation. Completing the spectrum sets this apparent orbital coherence to zero. A scalar rescaling of the trace cannot remove it. In the bosonic part of the same calculation the exterior coefficient multiplies $1/E^3$; that odd sign is essential to obtain the nonzero midpoint contribution.

## Analytic band edges

`semicircle(z, D=1)` and `chain(z, D=1)` give the Hilbert transforms for normalized densities with half-bandwidth $D>0$:

$$
\rho_{\mathrm{sc}}(E)=\frac{2\sqrt{D^2-E^2}}{\pi D^2},\qquad
\rho_{\mathrm{1D}}(E)=\frac{1}{\pi\sqrt{D^2-E^2}} .
$$

The semicircular DOS vanishes at both edges, whereas the chain DOS diverges as an inverse square root. Both densities vanish outside the band. With $r=\sqrt{z-D}\sqrt{z+D}$ chosen so that $r\sim z$ at infinity, the transforms are $2/(z+r)$ and $1/r$, respectively. The former avoids subtraction of nearly equal terms at large $z$. The latter diverges at $z=\pm D$. Both expressions provide independent checks of calculations using a tabulated density.

In C++ `band_root(z,D)` returns $r$. Below the lower edge $r$ is negative on the real axis. The principal square root of the product $z^2-D^2$ would give the wrong sign there. Two checks of the retarded branch are $G_{\rm chain}(-2D)=-1/(\sqrt3 D)$ and $G_{\rm chain}(0+i0^+)=-i/D$.

### Integrable power laws

`PowerBand(edge, end, exponent, weight=1)` in `<zeleno/power_band.hpp>` describes a band with a single power-law threshold. With $a$ the threshold, $b$ the opposite end and $t=(E-a)/(b-a)$, the density is

$$
A(E)=\frac{W(p+1)}{|b-a|}t^p,\qquad 0<t<1,\quad -1<p\le16.
$$

Either orientation is allowed. The total weight $W$ may be complex. For example, `PowerBand(1,0,-.5)` diverges at the upper edge. The conversion `band.as_band()` determines the constant prefactor from $W$ without sampling the singularity. The resulting `Band` can be combined with other continua and poles in `Spectrum.from_bands`.

`band.continuum(E)`, `band.moment(n)` through order 32, `band.occupation(T)` and `band.imaginary_time(tau,beta)` follow the scalar conventions. `band(z)` gives the dispersion integral, with the retarded limit on the real axis. At $z=a$ it is finite only for $p>0$, with value $-W(p+1)/[p(b-a)]$; at $z=b$ it diverges for nonzero weight. For thermal and dispersion integrals the final optional `atol` defaults to $10^{-11}$. Quadrature uses a power substitution or, near $p=-1$, $x=-\log t$. Near an interior pole it subtracts the analytic numerator at the pole. Close to a divergent edge it instead integrates the power on the half-line and subtracts the outside by a convergent expansion.

## Repeated dispersion integrals

For several bands `TransformPlan` caches independent full regular grids. It integrates clipped, algebraic and logarithmic bands directly and combines coincident endpoint terms before testing for a jump. `KramersKronigPlan(-pi*s)` accepts an entire real measure scaled to the signed imaginary part, including its lines. The optional endpoint subtraction requires regular bands at the requested boundary.

For a fixed scalar density on a possibly irregular mesh, `plan = TransformPlan(spectrum)` retains the interpolant, including any Steffen coefficients, for repeated evaluation. The calls `plan(z)`, `plan.evaluate(z, workers=1)` and `plan.evaluate_into(z, out, workers=1)` apply to a single frequency, a sequence of frequencies and preallocated arrays, respectively. The C++ interface in `<zeleno/batch.hpp>` takes spans. In Python the preallocated arrays must be contiguous one-dimensional CPU NumPy arrays of type `complex128` and equal length. The output must be writable. Identical arrays are allowed, but partial overlap is rejected. An exception during evaluation can leave a partly written output.

`KramersKronigPlan(energy, imaginary, interpolation=Interpolation.linear, signed_poles=[])` represents the signed imaginary part. A real pole residue $w$ contributes weight $-\pi w$ to `signed_poles`. The call `plan.evaluate(omega, constant=0, workers=1, endpoint=KKEndpoint.physical)` has the same endpoint conventions as `kramers_kronig`. For input in the form of a spectral density the corresponding result is the real part of `TransformPlan.evaluate`. The deprecated `TransformPlan.kk` requires a plan constructed from the signed imaginary part.

The plan stores a copy of the spectrum, panel shapes and 20 moments of each interval block about its center $c$. If its radius $r$ satisfies $r/|z-c|\le1/8$, the first 20 terms of the geometric expansion replace that block. For total absolute weight $V$ in the block the truncation error is bounded by

$$
\frac{V}{|z-c|-r}\left(\frac{r}{|z-c|}\right)^{20}.
$$

The bound excludes rounding and interpolation errors. The plan integrates the first two moments analytically and uses twelve paired Gauss–Legendre nodes for the rest, exact for these polynomials in exact arithmetic. Nearby panels retain their analytic logarithms. Discrete poles are summed directly; at extreme frequencies with unresolved total weight the plan combines the pole and continuum weights before evaluating the tail. For exceptionally small imaginary displacements in a gap it uses direct panel summation. See [numerical warnings](diagnostics.md).

The additional setup time and storage are useful when the same spectrum is evaluated repeatedly. Direct evaluation of `Spectrum` provides a reference in cases of strong cancellation. A positive number of workers divides the output frequencies among threads without changing the order of summation at any frequency. A change of spectrum requires a new plan.

## Broadening

`broaden(poles, omega, width, kernel)` returns the complex density $\sum_j w_j K(\omega,e_j)$. The three kernels are `Kernel.gaussian` (default), `Kernel.lorentzian` and `Kernel.log_gaussian` in Python, with the corresponding scoped names in C++, e.g., `Kernel::gaussian`.
Writing $u=(\omega-e)/b$, a Gaussian is $e^{-u^2}/(b\sqrt{\pi})$ and a Lorentzian is $1/[\pi b(1+u^2)]$. Here $b$ is an energy; the Gaussian standard deviation is $b/\sqrt{2}$.

For logarithmic broadening $b$ is dimensionless. On the same half-axis as the pole,

$$
K(\omega,e)=\frac{\exp[-(\log|\omega/e|/b)^2]}{b\sqrt{\pi}\thinspace|\omega|}.
$$

The kernel vanishes on the opposite half-axis and is undefined for a pole at zero. Each kernel integrates to unity over its full domain. On a finite mesh, truncation and insufficient sampling can both produce a loss of weight. The dependence on the width is particularly important for the identification of weak satellite peaks and the interpretation of higher spectral moments.

### Lorentzian broadening of complex residues

For a pole of unit residue at $e$, the function $G(\omega+ib)=1/(\omega-e+ib)$ gives a Lorentzian spectral density. For a complex residue $W=u+iv$, however,

$$
-\frac1\pi\mathrm{Im}\frac{W}{\omega-e+ib}
=\frac{ub-v(\omega-e)}{\pi[(\omega-e)^2+b^2]} .
$$

`broaden` returns the **complex density** $W K$. Its real part contains only the first term. For $W=i$, $e=0$ and $b=0.1$, the real part of this density vanishes everywhere, whereas the retarded expression at $\omega=0.1$ is $-5/\pi$. This dispersive contribution is essential for the [transient spectrum](../examples/quench/). For real residues the Lorentzian convolution of the spectral measure equals $-\mathrm{Im}\thinspace G(\omega+ib)/\pi$ at the same half-width $b$.

For a Gaussian with the same numerical $b$ the maximum is $1/(b\sqrt\pi)$ and the half-width at half maximum is $b\sqrt{\log 2}$. The Lorentzian has maximum $1/(\pi b)$ and half-width $b$. Matching the area and matching the peak height therefore require different comparisons. The Lorentzian has no finite absolute first moment on the full line, even when the underlying discrete spectrum has moments of every order.
