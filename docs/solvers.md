# Spectral operations for impurity solvers

These operations use energies relative to the chemical potential and $k_{\rm B}=\hbar=1$. The scalar C++20 headers, included by `<zeleno/zeleno.hpp>`, require only the standard library. The Python bindings call the same routines. For orbital matrices use the optional Eigen build and the corresponding `matrix_` headers.

## Integrating a spectral measure

For discrete lines $(E_j,w_j)$ and continuum bands $A_b$, `Spectrum.integrate` evaluates

$$
I[K]=\sum_j w_j K(E_j)+\sum_b\int_{l_b}^{r_b} A_b(E)K(E)\thinspace dE .
$$

The kernel takes a real energy and returns a finite real or complex number. `MatrixSpectrum.integrate` uses the same scalar kernel on each matrix element. **Each pole contributes its integrated weight times the kernel evaluated at the pole.** No width or mesh spacing enters this term. A pole lying exactly at a discontinuity uses the value specified by the caller.

For example, the density $A(E)=1/(2\sqrt{1-E})$ on $(0,1)$ has unit mass. Add a line of weight $1/4$ at $E=1$. A step that takes value $1/2$ at the threshold gives $I=1+1/8$:

```python
import zeleno as z

edge = z.Band([0,1], [.5,.5], right_power=-.5)
s = z.Spectrum.from_bands([edge], [z.Pole(1,.25)])
print(s.integrate(lambda e: z.fermi(e-1, 0)))   # 1.125
print(s.integrate(lambda e: abs(e-.3), cuts=[.3]))
```

```cpp
#include <zeleno/spectrum.hpp>
#include <iostream>

int main() {
  const zeleno::Band edge({0.,1.},{.5,.5},0.,-.5);
  const auto s = zeleno::Spectrum::from_bands({edge},{{1.,.25}});
  std::cout << s.integrate([](double e) { return zeleno::fermi(e-1,0); }) << '\n';
  std::cout << s.integrate([](double e) { return std::abs(e-.3); },{.3}) << '\n';
}
```

Integration splits at the window boundaries, knots and supplied `cuts`, skipping empty panels. On regular panels a 7/15-point Gauss–Kronrod pair estimates the error; the subinterval with the largest estimate is bisected first. Bands with powers or logarithms use double-exponential quadrature with the singular factors included in the weight. Continuum samples approaching a cut use the interior side when rounding would put them exactly on it. Terms are accumulated with compensated real and imaginary sums.

Specify known singularities in `Band` rather than tabulating large finite values in their place. Split the spectrum into bands at internal singularities. For a cusp or step in $K$, supply its energy in `cuts`; bracket a narrow peak with cuts on both sides. The absolute tolerance `atol` controls a quadrature estimate for the represented spectrum. It cannot account for unresolved input structure or certify a feature missed by every probe. An unbounded kernel, principal value or distribution requires a separate prescription. In particular use the built-in resolvent for a real-axis Hilbert transform.

## Thermal weights and convolution

`s.reweight(kernel)` returns the measure $K(E)\thinspace d\mu(E)$ for a continuous kernel. It multiplies each line exactly and interpolates the product of the smooth band prefactor and $K$, retaining the original edge factors. Use `integrate` directly for a single number to avoid this extra interpolation.

`occupied, empty = s.thermal_split(T)` uses $f_T(E)$ and $f_T(-E)$, respectively. Computing both factors directly retains exponentially small weights. At $T=0$ the two windows divide at zero and each receives half of a zero-energy pole. At positive $T$ the two interpolations are independent; check the sum of their masses at the desired resolution.

`convolve(a,b)` adds energies and multiplies weights without complex conjugation. Two lines give a line at the sum energy. A line and a band give a translated, scaled band. A pair of continua contributes

$$
C(\omega)=\int A(E)B(\omega-E)\thinspace dE .
$$

The integration follows the overlap of the two sets of panels. A four-point Gaussian rule integrates the product of two regular cubics exactly up to roundoff. Factored bands use double-exponential quadrature. A shrinking overlap of two power-law edges with exponents $p,q$ gives a threshold proportional to $|\omega-\omega_0|^{1+p+q}$. Opposite edges meeting inside the support can produce a logarithm when $p+q=-1$. The output treats divergent powers and these logarithms explicitly and interpolates the remaining prefactor. A nonvanishing or divergent threshold with additional logarithms in its input factors can exceed this representation and is rejected.

For particle-hole pairs use `convolve(occupied.reflected(), empty)`, so the transfer is final minus initial energy. The mass must approach $M_0^{\rm occ}M_0^{\rm empty}$. This phase space differs from the commutator spectrum and from a susceptibility including a vertex. See the [atomic response](../examples/atomic-response/).

## Lehmann representation

Supply eigenenergies $E_m$ of $H-\mu N$ and operator matrices in the **same eigenbasis**. `lehmann(energies, a, b, beta)` uses $A_{mn}=\langle m|A|n\rangle$ and $B_{mn}=\langle m|B|n\rangle$ for the correlator of $A$ with $B^\dagger$. Omitting `b` sets $B=A$. In C++ `OperatorTable` is a vector of rows of complex numbers. With $P_m=e^{-\beta E_m}/Z$, the line at $\omega=E_n-E_m$ has weight

$$
w_{mn}=(P_m\pm P_n)A_{mn}B_{mn}^\ast ,
$$

with plus for fermions and minus for bosons. Energies are shifted by the ground energy before exponentiation. `beta=0` gives equal probabilities; infinite $\beta$ averages over all exactly degenerate ground states. Small bosonic differences use `expm1`. Only exactly equal line energies are combined.

`LehmannResult.spectrum` holds the dynamical measure. For bosons the equal-energy block is absent from the commutator but contributes

$$
C_{\rm stat}=\sum_{E_m=E_n}P_m A_{mn}B_{mn}^\ast .
$$

`static_weight` returns this correlation, including off-diagonal entries within degenerate subspaces. Pass it to `boson_time`; it contributes $-C_{\rm stat}$ in imaginary time and $-\beta C_{\rm stat}$ to the zero Matsubara mode. Subtract the disconnected expectation value separately for a connected correlator.

`matrix_lehmann(energies, operators, beta)` forms all pairs of the supplied operators. The two axes of `MatrixLehmannResult.spectrum` and `static_weight` index operators, not eigenstates. See the [complex orbital rotation](../examples/matrix-lehmann/).

## Equal-time Matsubara sums

`matsubara_sum` evaluates $\beta^{-1}\sum_n e^{i\omega_n0^+} F(i\omega_n)$, the $0^-$ limit. Supply a scalar `GF` with $\beta$ or a full `MatsubaraGF` with its known moments. For a raw array give the values in increasing frequency order, $\beta$ and the moments. For $N$ positive frequencies use $n=-N,\ldots,N-1$ for fermions and $n=-N,\ldots,N$ for bosons. Include the complete bosonic zero mode once.

For $F(z)\sim\sum_{p=1}^P c_p/z^p$, add $c_1/2$ to the symmetric finite sum. For each even $p\le P$ also add

$$
\frac{2(-1)^{p/2}c_p}{\beta}
\left(\frac{\beta}{2\pi}\right)^p
\sum_{j=0}^\infty (j+a)^{-p},\qquad
a=\begin{cases}
N+1/2 & \text{fermions},\\
N+1 & \text{bosons}.
\end{cases}
$$

An Euler–Maclaurin expansion sums the distant remainder after the first omitted terms. Odd powers beyond the jump cancel between partners. Only the **omitted** frequencies use this expansion, avoiding large subtractions at small $|\omega_n|$. A moment array starts with $c_1$ and has at most 17 entries; `[]` gives a bare symmetric sum without the jump. For a `GF`, `moments` is a count (default 8), derived from `high_frequency` after checking that the linear and constant terms vanish.

`matsubara_sum_product(a,b,beta)` multiplies the Laurent series before applying this prescription. A static self-energy is allowed if the product decays. `bubble(a,b,beta,transfer)` gives the one-spin particle-hole bubble

$$
-\frac{1}{\beta}\sum_n A(i\omega_n)B(i\omega_n+i\nu_m),\qquad
\nu_m=2\pi m/\beta ,
$$

where `transfer` is the integer $m$. Use $|m|<N$ and converge `count` well beyond both the transfer and the physical excitation energies in frequency units. A finite-order tail is an approximation, even with exact moments.

For the full transfer spectrum use [local diagrams from spectra](diagrams.md). The particle-hole commutator and `bubble` have opposite signs in the conventions above. The static term must be included separately at $m=0$.

## Adaptive decomposition and compression

`GF.decompose_adaptive` and `MatrixGF.decompose_adaptive` use the isolated-pole search of `decompose` and refine the jump of each inverse on its continuum. Input knots and optional real `grid` points seed the interpolation. Scalar sign changes of the real part are bisected to find narrow resonances. The integrated spectral weight is checked against the $1/z$ coefficient; a mismatch raises an error. Verify the resulting propagator independently at frequencies of interest, especially for small satellite peaks. An isolated root closer to a band edge than the representable energy spacing can remain unresolved. See the [gapped bands](../examples/gapped-bands/).

For scalar measures `refine` adaptively converts smooth prefactors to linear tables. `regrid` uses a supplied covering mesh, keeping window ends and zero knots. `simplify` removes redundant knots by testing the largest discrepancy from each proposed chord. `compress_poles(tolerance)` groups nonnegative residues within an energy span measured from the first line of each group. Their weighted centroid preserves the zeroth and first moments up to roundoff. Signed or complex lines need a different compression criterion.

Adaptive interpolation tests the midpoint and both quarter points of a chord with `atol` and `rtol` applied to the prefactor (matrix Frobenius norm for orbital inverses). For inverse bands and continuum convolutions the absolute tolerance is multiplied by $\sqrt{W/h}$ on a subinterval of width $h$ in an output interval of width $W$, allowing for slow logarithmic convergence near a threshold. The half-interval next to a classified [soft zero](gf.md) normally uses the unscaled tolerance. If only the opposite side is linear, a residual inverse logarithm remains on the side of power $p>1$; the multiplier there is $(W/h)^{\min(1,p-1)/2}$. `max_points` limits each adaptive table. These are local estimates; test convergence against tighter tolerances, additional seed points and sum rules.

For a prescribed error on a set of complex frequencies or an occupation, use `compress`. The [finite bath construction](baths.md) derives its bounds and extends discretization and Lanczos tridiagonalization to positive matrix measures.

## Comparing measures

- `gf_distance(a,b,mesh)` returns $\max_j|G_a(z_j)-G_b(z_j)|$ on the supplied mesh.
- `moment_distance(a,b,orders,scale,origin)` takes the largest absolute difference of moments of $(E-\mathrm{origin})/\mathrm{scale}$ from order zero through `orders-1`. Centering and scaling precede exponentiation. These two comparisons also accept complex spectral weights.
- `wasserstein_distance(a,b)` requires nonnegative unit-mass measures. It normalizes each within `mass_tolerance` and integrates $|F_a(E)-F_b(E)|$, where $F$ denotes cumulative mass. The integration splits at every jump and panel boundary. This distance has units of energy; a translation by $d$ gives $|d|$.

## Bath discretization and continued fractions

`discretize(s,edges)` keeps the original poles of a nonnegative scalar measure and replaces each connected part of a bin by its mass and centroid. This preserves $M_0,M_1$ and avoids placing a level in a gap. `logarithmic_grid(D,lambda_,shells,twist)` includes $0,\pm D$ and $\pm D\Lambda^{-(j+\mathrm{twist})}$ for $j=0,\ldots,\mathrm{shells}-1$, $\Lambda>1$, $0<\mathrm{twist}\le1$.

`to_chain` returns a `JacobiChain` with `mass` $M_0$, `onsite` energies $\epsilon_j$ and positive `hopping` amplitudes $t_j$. Evaluation starts at the last site and proceeds backwards:

$$
g_j(z)=[z-\epsilon_j-t_j^2g_{j+1}(z)]^{-1},\qquad
g_{L-1}(z)=(z-\epsilon_{L-1})^{-1},\qquad G(z)=M_0 g_0(z).
$$

For a pure star the default length is the number of distinct nonzero-weight levels. Lanczos starts with amplitudes $\sqrt{w_j/M_0}$ and uses two passes of modified Gram–Schmidt against all earlier vectors. `truncated(L)` keeps the first $L$ sites. `spectrum()` uses shifted tridiagonal QL iteration, accumulating the eigenvector components at the coupled end. On logarithmic chains it starts deflation from the small-hopping end.

For a continuum specify 1 to 1024 sites. The inner product uses positive auxiliary nodes: Gauss–Legendre on polynomial panels and an oversampled double-exponential rule on factored panels. For $Q$ auxiliary nodes, retaining $L$ Lanczos vectors takes $O(QL)$ memory and $O(QL^2)$ work. `gauss_quadrature(s,L)` returns the spectral lines of this chain. In exact arithmetic the $L$-node Gaussian rule matches moments through $2L-1$ of the inner-product measure. Check numerical accuracy against the original spectrum. Gaussian nodes may lie in gaps and need not be physical bound states. The [flat bath](../examples/bath-chain/) compares this construction with truncation after logarithmic discretization.
