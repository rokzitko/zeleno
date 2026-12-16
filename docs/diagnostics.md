# Diagnostics and numerical reliability

## Independent checks on an impurity calculation

A sum rule provides an independent test only if it has not already been imposed. For instance, unit normalization of a rescaled spectrum gives no information on missing transitions. Similarly, repeating the Kramers–Kronig transformation used to obtain the real part cannot validate the assumed high-energy tails. For an equilibrium impurity three complementary checks are available:

1. **Spectral sum rules.** The equal-time anticommutator fixes $M_0$ and the equation of motion fixes $M_1$. An independent measurement of the occupation tests the thermally weighted spectrum. For a matrix, the smallest eigenvalue can reveal negative spectral weight that is invisible in the trace.
2. **Self-energy estimators.** Differences between the Dyson and equation-of-motion estimates are most informative before any lower bound on the damping is imposed. At the frequency of largest disagreement the magnitude of $G$ and the conditioning of the matrix problem help identify the source of the discrepancy.
3. **Convergence and statistical uncertainty.** Separate variations of frequency cutoff, mesh spacing, broadening and fit interval probe distinct systematic effects. Repeating the calculation on paired statistical samples estimates the statistical uncertainty, which can be small even in the presence of substantial bias.

For example, in the [resolution calculation](../examples/resolution/) two discrete poles give $-\mathrm{Im}\thinspace G(0.5i)=0.78049$. Gaussian broadening followed by tabulation gives $0.91216$. Increasing the width from $0.5$ to $0.65$ changes the latter by only $0.00558$. The local dependence on the broadening parameter thus underestimates the difference of $0.13167$ from the unbroadened result by more than an order of magnitude.

## Can the data come from one positive measure?

The following checks address different questions. The first uses only off-axis samples, the second only moments, and the third a specified reference function. They return a `Finding` or a list of findings (`Report` in C++). The scalar functions are in `<zeleno/causality.hpp>`. The `matrix_check_causality`, `matrix_check_moments` and `matrix_check_samples` counterparts use `<zeleno/matrix_causality.hpp>` and the same orbital basis at every frequency.

### Causality at several frequencies

For upper-half-plane points $z_i$ and $G_i=G(z_i)$, `check_causality(points,values)` forms the Pick matrix

$$
P_{ij}=\frac{G_j^\dagger-G_i}{z_i-\bar z_j}
=\int\frac{d\mu(E)}{(z_i-E)(\bar z_j-E)}.
$$

The integral identity holds for a Cauchy transform of a positive measure, also with an added Hermitian constant. Hence $P$ is positive semidefinite: its quadratic form is the integral of a squared norm. For $n$ samples of $d$ orbitals it has size $nd\times nd$. Each diagonal block is $-\mathrm{Im}\thinspace G_i/\mathrm{Im}\thinspace z_i$, with the matrix imaginary part $(G-G^\dagger)/(2i)$. A pointwise sign check tests only these diagonal blocks. The full matrix can have a negative eigenvalue even if all diagonal blocks are positive.

```python
import zeleno as z

points, values = [1j,3j], [-.5j,-.1j]
p = z.check_causality(points,values)
print(p.value,p.status)                     # -0.01072195, failed
print(z.check_causality(points,values,[.03,.03]).status)  # inconclusive
```

In this [two-sample test](../examples/causal-samples/) the determinant is $-7/1200$. A failed test rules out an exact positive-measure representation within the stated tolerances. A pass alone does not impose the mass, high-frequency behavior, support or agreement with independent data. In particular a real constant passes. Remove growing polynomial terms before testing a decaying propagator. Do not apply this positivity criterion to a generic signed commutator or to an individual off-diagonal matrix element.

### Moments and support

Pass $M_0,M_1,\ldots,M_m$ in ascending order to `check_moments`. The code checks Hermiticity and tests the largest Hankel matrix $H_{ij}=M_{i+j}$, $0\le i,j\le\lfloor m/2\rfloor$. For any polynomial $p(E)$ of admissible degree, the associated quadratic form is $\int p^\dagger d\mu\thinspace p\ge0$. For scalar data this includes $M_0M_2\ge M_1^2$.

For `support=(l,r)` each polynomial nonnegative on $[l,r]$ supplies a further necessary test. Multiply the measure by the indicated polynomial and test its Hankel matrix using all available orders:

| Highest order $m$ | Additional blocks with $k=i+j$ | Index range |
|---|---|---|
| $2s+1$ | $M_{k+1}-lM_k$ and $rM_k-M_{k+1}$ | $0\le i,j\le s$ |
| $2s$, $s\ge1$ | $-M_{k+2}+(l+r)M_{k+1}-lrM_k$ | $0\le i,j<s$ |

For instance `check_moments([1,0,2],(-1,1))` passes the Hankel test but violates $M_2\le M_0$. With only $M_0$ no support information is available. The tests do not solve the inverse moment problem or recover a unique spectrum. For ill-conditioned data it is preferable to form moments of $(E-c)/D$ directly, transforming the support and uncertainties consistently. Large raw powers can hide violations in low orders.

### Measurement errors and cross-axis consistency

The optional `errors` array contains a nonnegative **absolute bound** per sample or moment. For matrices a Frobenius bound suffices. For example, if $\lVert\delta G_i\rVert\le e_i$, the perturbation of a Pick block is bounded by $(e_i+e_j)/|z_i-\bar z_j|$. For moment blocks the code uses the sum of errors weighted by the absolute polynomial coefficients. The maximum row sum of these block bounds gives a bound $B$ on the perturbation of every eigenvalue. No independence assumption is needed. A standard deviation is not automatically such a bound.

For a positivity matrix $P$ of dimension $N$, the eigensolver tolerance is $\tau=\mathrm{atol}+32N\epsilon\lVert P\rVert_\infty$. This scale can be too small to describe rounding **before** the matrix is assembled. For example, a unit line at $E=1$ has moments $[1,1,1]$ and saturates the support inequality for $[0.2,1]$. The three terms in the support test are of order one even though their sum vanishes. Likewise, nearby Pick points close to the real axis amplify errors in the difference of the samples.

The code estimates a formation error $R$ by the same block row sums as for $B$, taking $4\epsilon$ times the magnitude or Frobenius norm of each input in place of its measurement error. A scalar Pick diagonal needs no such term because the real part cancels identically. This estimate accounts for ordinary rounding, not quadrature or statistical uncertainty. Supply `errors` for known input uncertainties.

The smallest eigenvalue is reported in `value`; `note` gives $B$, $R$ and $\tau$. Values below $-B-R-\tau$ fail. Values at least $B-\tau$ pass. The interval between is inconclusive. For non-Hermitian moments the largest entry of the anti-Hermitian part is checked separately before the Hermitian parts enter the positivity tests. The dense cyclic Jacobi eigenvalue calculation takes $O(N^2)$ memory and $O(N^3)$ work per sweep. Use representative subsets for large grids; a failing subset already disproves consistency.

`check_samples(g,points,values,errors,atol)` instead evaluates a supplied `GF` at each point. Mix real frequencies, finite retarded offsets and Matsubara points in the same list. Each finding reports the absolute or Frobenius discrepancy in `value` and the allowed `atol` plus input bound in `expected`. Real arguments select the retarded boundary. Compare a broadened measurement at its actual $\omega+i\eta$, and exclude singular evaluation points.

```python
import zeleno as z

s = z.Spectrum.from_poles([z.Pole(-1,.5),z.Pole(1,.5)])
report = z.check_samples(z.GF(s),[0,1j,3j],[0,-.5j,-.25j])
print([p.value for p in report])             # 0, 0, 0.05 (up to rounding)
```

Here both imaginary samples pass the Pick test together, but the second is inconsistent with the proposed two-line spectrum. Comparing with a specified function avoids an analytic continuation of noisy data.

## Numerical warnings

Exceptionally disparate energy or time scales can make a result sensitive to the precision of the supplied coordinates. Numerical warnings indicate when the units and precision of the original data merit examination. They do not modify the mesh, the weights or the physical width. With double-precision machine epsilon $\epsilon=2^{-52}$ the criteria are:

- **Thermal and Fourier integrals:** consecutive energy or time knots less than 64 local floating-point spacings apart. Possible causes include nearly duplicate entries and a large time origin. For late-time data, storing times relative to a common origin preserves small time differences.
- **Interpolation across zero:** the nearer endpoint is less than $64\epsilon$ times the interval width from zero. The result can be sensitive to the specified chemical potential. An explicit knot at zero is unambiguous.
- **Adaptive NRG convolution:** an inelastic line has $b_i|E_i|\le 64\epsilon\sigma$. Such a line may represent a nominally elastic transition. The convolution retains its specified energy.
- **Dispersion in a gap or outside the band:** $0<|\mathrm{Im}\thinspace z|<64\epsilon d$, where $d$ is the distance from $\mathrm{Re}\thinspace z$ to spectral support. A small absolute error in $G$ can dominate $1/G$ near a zero. Compare with the [independent gap residue](dyson.md).
- **Band threshold:** the real projection lies on the edge panel and the distance in the complex plane to a divergent threshold is less than $64\epsilon$ times that panel's width. A subnormal nonzero distance to either edge of a logarithmically weighted band also triggers a warning; the quadrature rescales energies internally. Check the units and precision of the threshold and probe energies. A small relative shift of either can change their difference substantially.
- **Cached transform:** $64\epsilon |z|$ exceeds the support radius and $|M_0|$ is at most $64\epsilon$ times an estimate of the absolute spectral weight. The first nonvanishing moment then determines the leading asymptote. A vanishing commutator sum can be physical.
- **Forward Dyson equation:** cancellation in $I-G_0\Sigma$ exceeds $2^{26}=1/\sqrt{\epsilon}$. The represented inputs can determine a precise answer that changes substantially if one input is rounded.

Python issues `ZelenoNumericalWarning`, a subclass of `RuntimeWarning`. To treat these warnings as errors for a calculation:

```python
import warnings
import zeleno as z

with warnings.catch_warnings():
    warnings.simplefilter("error", z.ZelenoNumericalWarning)
    g = z.dyson(-1j, 0.25).value
```

In C++ the default handler writes to `std::cerr`. Use `auto old = zeleno::warning_handler.exchange(callback);` with a thread-safe function of signature `void(const std::string &)` or `nullptr` to disable delivery. Restore it with `zeleno::warning_handler.store(old);`. A batch combines repeated warnings of the same kind and reports the worst case on the calling thread, with zero-based indices for vector probes.

## Sum rules and diagnostic reports

`diagnose_fermion(spectrum, atol=1e-8, first_moment=None, temperature=None, measured_occupation=None)` is for a canonical diagonal equilibrium propagator. It checks unit weight, nonnegative real residues and continuum density, then any supplied moment and occupation references. Each band has a separate positivity check on its stored prefactors, including knots outside a clipped window. For linear and Steffen interpolation nonnegativity at the knots implies nonnegativity throughout each panel. Each declared pole is tested individually. For contributions of opposite sign to the same transition, the physical residue is their sum.

The comparison tolerance is absolute in the units of the reported quantity. The positivity test reports every negative input, however small, without renormalizing, clipping or fitting the data. A finite frequency window can account for a deficit in the integrated weight. Its dependence on the cutoff distinguishes this contribution from an error in the included transitions.

`diagnose_quench(quench, t2, atol=1e-8)` checks the unit equal-time anticommutator for a diagonal fermion. An equilibrium positivity test is marked inapplicable. For anomalous functions and general operator pairs the appropriate reference is the equal-time expectation of the corresponding anticommutator, which need not be unity.

In C++, `Report` is a `std::vector<Finding>`; in Python it is a list. Each `Finding` has `test`, `status`, `value`, `expected`, `frequency` and `note`. Absent fields are empty optionals in C++ and `None` in Python. In the `Status` enumeration, `passed` and `failed` refer to the stated test, `inconclusive` to insufficient evidence and `not_applicable` to an unmet physical assumption. The C++ status names are `pass`, `fail`, `inconclusive` and `not_applicable`. Python `format_report(report)` makes a Markdown table; `report_dict(report)` gives a record suitable for `json.dumps`.

## Dyson equation and self-energy

For a scalar subtraction $a-b$, `cancellation` is $\kappa=(|a|+|b|)/|a-b|$. It is infinite for a zero result. `diagnose_cancellation(omega, results, max_cancellation)` reports the largest factor and its frequency for a list of `DysonResult` objects or a `DysonSeries`. The `note` estimates how many decimal digits the input precision permits at that frequency.

If both terms have relative errors of order $p$, the triangle inequality gives an error scale $p(|a|+|b|)$ for their difference. Thus $\log_{10}\kappa$ counts decimal digits at risk. `attainable_digits(cancellation, relative_error)` returns the estimate

$$
d=\max\left(0,-\log_{10}\left[\max(p,\epsilon)\max(1,\kappa)\right]\right),
\qquad \epsilon=2^{-52}.
$$

The default $p=\epsilon$ is the binary64 spacing at unity. Supply a larger nonnegative finite `relative_error` for less precise terms. For example, $\kappa=10^8$ leaves about 7.65 digits at binary64 precision but only two for $p=10^{-10}$. An infinite factor gives $d=0$: relative accuracy is unresolved, including at a genuine zero. Use an absolute error scale there.

This estimate concerns sensitivity to the input values. Compensated arithmetic can produce a very accurate answer for the rounded inputs even when $d=0$. Conversely, neither a small factor nor a small residual bounds the physical error due to discretization, broadening or statistical noise. Correlated errors can cancel; propagate paired measurements together. The [Hubbard atom](../examples/dyson-grid/) compares the estimate with the actual error for a known self-energy.

### Matrix solves

Matrix routines use full-pivoting LU decomposition. For $AX=B$, `reciprocal_condition` estimates the inverse condition number of $A$ in the matrix 1-norm. The scaled `relative_residual` is

$$
\frac{\Vert AX-B\Vert_F}{\Vert A\Vert_F\Vert X\Vert_F+\Vert B\Vert_F}.
$$

`matrix_dyson` returns `MatrixDysonResult` with these diagnostics, `value` and `cancellation`. The latter measures sensitivity when forming the equation, before the solve:

$$
\frac{\Vert I\Vert_F+\Vert G_0\Sigma\Vert_F}{\Vert I-G_0\Sigma\Vert_F}.
$$

The matrix self-energy and bath routines return `MatrixEstimate`, which reports the analogous ratio for the terms of the estimator. For `matrix_self_energy` this concerns $G-G_0$; the condition and residual are the smaller reciprocal condition and larger residual of its two solves. For `matrix_hybridization` the solve diagnostics refer to the [compensated system](dyson.md), whereas the cancellation factor remains $(\Vert\zeta\Vert_F+\Vert G^{-1}\Vert_F)/\Vert\Delta\Vert_F$. For the Schur complements the factor concerns the final combination. A matrix norm can hide a poorly resolved individual entry.

`diagnose_conditioning(omega, results, min_rcond, max_residual, max_cancellation)` accepts both types of results. The fifth argument defaults to $2^{26}$ for `MatrixDysonResult` and is required for `MatrixEstimate`. The report locates the worst frequency for each diagnostic independently. The coordinates are real, e.g., $\omega_n$ for data evaluated at $i\omega_n$. An excessive residual fails the test, while a small reciprocal condition number or large cancellation makes the estimate inconclusive. An infinite cancellation factor is recorded with an absent value and an explanation.

The condition and cancellation notes give **separate** digit estimates. The former uses $1/r$ in place of $\kappa$, with $r$ the reciprocal condition estimate; $r=0$ gives zero digits. They describe different operations and can refer to different frequencies. Neither gives the total forward error. For example, two nearly equal scalar multiples of the identity can lose a bath signal even when the solve has condition number one and zero residual.

### Damping before and after clipping

`scan_self_energy(omega, sigma, floor=0)` takes scalar retarded samples on an increasing real mesh. The `SelfEnergyScan` records `minimum_damping` and its `frequency` for the supplied $\Gamma=-\mathrm{Im}\thinspace\Sigma^R$. `violations` counts strictly negative damping, while `clipped` counts samples with $\Gamma$ below the nonnegative `floor`. A positive floor can change perfectly causal data.

The `raw` samples are preserved. In `corrected` the damping is $\max(\Gamma,\mathrm{floor})$ and the real part is unchanged. The two scans from `compare_self_energy` use this same pointwise prescription. The signs of the original data can reveal a systematic bias that is no longer apparent after clipping. `spectral_self_energy` instead reconstructs the dispersive part from the spectral estimate.

## Matrix causality and Nambu convention

`damping(f)` returns the Hermitian matrix $\Gamma=-(F-F^\dagger)/(2i)$. For a retarded equilibrium fermionic propagator in an orthonormal basis, $\Gamma/\pi$ is the spectral matrix. A negative eigenvalue implies negative spectral weight for some linear combination of orbitals, even if all diagonal entries are positive. Positivity imposes no sign condition on an individual off-diagonal entry.

In the [two-orbital example](../examples/matrix/) the damping of $v=(\cos(\theta/2),e^{i\phi}\sin(\theta/2))^T$ is $1-2\sin\theta\sin\phi$. It equals one in either basis orbital and reaches $-1$ in a superposition with equal amplitudes.

![The white contour bounds the region of negative damping. Projection removes the negative eigenvalue while preserving the upper one.](figures/matrix.png)

`project_damping(f, floor=0)` returns a `Projection` containing a **new** matrix in `value`, `minimum_eigenvalue` before correction, and `correction_norm`. It holds the Hermitian part fixed and raises eigenvalues below `floor` to that value. This minimizes the Frobenius norm of the change under this pointwise bound. The input is preserved. A positive floor introduces damping. Independent projections at each frequency enforce neither the dispersion relations nor the spectral sum rules. Both require separate checks after projection.

`nambu_rotate(f, phase)` assumes a spinor of dimension $2N$ ordered with particles first and holes second. Under the basis transformation $F\mapsto UFU^\dagger$ with $U=\mathrm{diag}(1_N,e^{i\phi}1_N)$, the particle-hole block acquires a factor $e^{-i\phi}$. A comparison of anomalous matrix elements from different solvers requires a common spinor ordering and phase convention.
For example, Struktura's `nambu_self_energy` converts an input phase $\phi$ **to** its canonical basis. For particle-then-hole input that conversion corresponds to `nambu_rotate(f, -phase)`.

## Constrained spectral reconstruction

Independent knowledge of the spectral moments permits a constrained estimate of a positive spectral density from noisy data. The scalar fit is `reconstruct_spectrum(spectrum, moments, errors=[], atol=1e-11, limit=10000)`. With Eigen, `reconstruct_matrix_spectrum` accepts matrix data and adds `nambu=False` before `atol`. The C++ headers are `<zeleno/reconstruction.hpp>` and `<zeleno/matrix_reconstruction.hpp>`.

The fit variables $X_j$ are the prefactors at the knots of each band in input order, followed by the integrated pole weights in input order. For regular bands the prefactors are densities. Positions, active windows, edge powers, logarithm orders and pole energies are fixed. Each continuum basis function is a piecewise linear hat function multiplied by the algebraic and logarithmic factors on the active interval. Only linear prefactor interpolation is supported. A gap between distinct bands is preserved exactly, whereas zero-valued knots within a band are fit variables and may acquire weight.

Let $B_j$ denote the corresponding input and $\phi_j$ its basis function or a delta function of unit weight. The fit solves

$$
\min_{X_j\succeq 0}\ \sum_j\frac{\lVert X_j-B_j\rVert_F^2}{\sigma_j^2},
\qquad \sum_j X_j\int E^k\phi_j(E)\thinspace dE=M_k .
$$

The targets are one to nine consecutive moments starting at $M_0$. For a canonical fermion in an orthonormal basis $M_0$ is unity or the identity matrix. A self-energy generally has a different normalization. The target moments must refer to the same energy origin and account for any omitted tails. The argument `errors` gives a positive standard deviation per variable, shared by every entry of one matrix. The default assigns unit weights and thus fixes a numerical scale for comparing densities with integrated residues. The Frobenius norm is invariant under orbital rotations. The fit neglects inter-frequency covariance.

For the [five measured lines](../examples/reconstruction/), the constraints are unit total weight and vanishing first moment:

```python
import numpy as np
import zeleno as z

e, w, sd = np.loadtxt("examples/reconstruction/input.dat").T
raw = z.Spectrum(poles=[z.Pole(x, y) for x, y in zip(e, w)])
fit = z.reconstruct_spectrum(raw, [1.,0.], errors=sd)
print(fit.chi_square, fit.max_pull, fit.moment_errors)
retarded = fit.spectrum(.1+.001j)
```

The result is $\chi^2\simeq10.796$, with a maximum correction of three standard deviations and both moment residuals below $10^{-11}$. At $0.1+0.001i$ the corrected propagator is approximately $-0.173049-0.001680i$. The imaginary offset specifies the frequency of evaluation and is independent of the fit.

`chi_square` is the minimized sum above, `max_pull` the largest individual correction in units of its standard error, and `moment_errors` the absolute residual norms computed from the fitted spectrum. `iterations` counts projections. Positivity holds between knots by convexity. The fitted spectral measure determines the full retarded propagator by dispersion, up to a separately supplied static term. The fit requires neither independent real-part data nor analytic continuation from Matsubara data. The positivity constraint is generally inappropriate for mixed operator pairs, commutator spectra and transient spectra.

The Python result is `Reconstruction` or `MatrixReconstruction`; C++ specializes `Reconstruction` on `Spectrum` or `MatrixSpectrum`. The field `spectrum` contains the corrected measure. Comparison with the original input gives the shift in any observable induced by the fit.

The algorithm rescales variables by their uncertainties, orthonormalizes the moment rows and updates the moment multipliers using the residual. With scalar normalization alone it uses the slope from the currently positive weights. Each step projects onto the positive cone by discarding anti-Hermitian parts and negative eigenvalues. The final check requires $\lVert\delta M_k\rVert_F\le\mathrm{atol}\max(1,\lVert M_k\rVert_F)$ for every target. Dependent rows and provably incompatible targets raise an error. For example, on lines at $-1,0,1$ a positive measure must have $M_2\ge |M_1|$. Exhausting `limit` also raises an error; slow convergence near a boundary does not by itself prove infeasibility.

For the full redundant spinor $(d_1,\ldots,d_N,d_1^\dagger,\ldots,d_N^\dagger)^T$, `nambu=True` imposes

$$
A(E)=P A(-E)^T P,\qquad M_k=(-1)^k P M_k^T P,
\qquad P=\begin{pmatrix}
0 & I_N \\
I_N & 0
\end{pmatrix}.
$$

Bands and pole energies must have exact reflection partners with equal errors. Paired bands have reflected grids and windows and exchanged edge powers and logarithm orders. A symmetric band can be its own partner. The projection acts on the average of each pair in a common basis; its partner follows by reflection. A reduced spinor such as $(d_\uparrow,d_\downarrow^\dagger)^T$ need not obey this relation and requires a separate symmetry analysis.

### Interpreting a constrained solution

For a scalar pole-only fit with two moment constraints, let $J$ be the set of lines whose corrected weights are positive. Minimization on this set gives $w'_j=w_j+\sigma_j^2(a+bE_j)$ for $j\in J$ and zero otherwise. The multipliers satisfy

$$
\begin{pmatrix}
\sum_J \sigma_j^2 & \sum_J \sigma_j^2 E_j\\
\sum_J \sigma_j^2 E_j & \sum_J \sigma_j^2 E_j^2
\end{pmatrix}
\begin{pmatrix}
a \\
b
\end{pmatrix}
=\begin{pmatrix}
M_0-\sum_J w_j \\
M_1-\sum_J E_j w_j
\end{pmatrix}.
$$

The omitted lines must have nonpositive unconstrained predictions with the same multipliers. In the [five-line example](../examples/reconstruction/) removing the central line makes the off-diagonal sums vanish. The missing weight is $0.16$ and the missing first moment is $0.12$. The weight at $+1$ increases by about $0.12666$, that at $-1$ by only $0.01127$. Equal errors on these two lines do not imply equal corrections when the first moment is constrained.

The central weight changes by three standard deviations and reaches the positivity boundary at zero. This constrained value does not establish an empty spectral interval at a significance of three standard deviations. In the [singlet reconstruction](../examples/matrix-nambu/) positivity constrains the eigenvalues. The restored anomalous entries are $-0.4$ and $+0.4$; replacing the negative entry by zero would violate the matrix sum rule.

## Extracting moments

With Eigen, `fit_tail(z, values, count, constant=0)` determines complex coefficients in

$$
F(z)-F_\infty\simeq\sum_{k=0}^{p-1}\frac{M_k}{z^{k+1}},
\qquad p=\mathrm{count}.
$$

The fit interval contains at least $p$ nonzero complex frequencies in the asymptotic regime, with $1\le p\le32$. The columns use powers of $\min_j |z_j|/z$, and a column-pivoted QR factorization solves the unweighted least-squares problem. The `TailFit` result gives `moments` and `rms_residual`. Rank deficiency raises an exception. Stability under an increase of the lower cutoff and a change of $p$ helps identify poorly determined moments. A small residual alone gives no error bound on extrapolated coefficients.

## Low-energy scales

`low_energy(omega, sigma, half_width)` uses an unweighted fit on $|\omega|\leq h$ to the retarded self-energy:

$$
\mathrm{Re}\thinspace\Sigma=a+b\omega,\qquad
-\mathrm{Im}\thinspace\Sigma=c+d\omega^2 .
$$

The `LowEnergy` result records `points` inside `half_width`. Its `z` is $Z=1/(1-b)$, `damping` is $c$, and `rms_residual` refers to the complex fit. The quasiparticle half-width in the linearized propagator without other damping is $Zc$, not $c$. The ansatz assumes a regular low-energy expansion with negligible odd damping term and breaks down at a self-energy pole. At least three samples spanning zero are required. On an irregular mesh dense regions have greater weight.

The option `fit=SlopeFit.cubic` adds independent quadratic and cubic terms to the real part only. The numerical fit subtracts a common ordinate and uses QR factorization in $\omega/h$. A cubic requires at least four distinct samples spanning zero. A numerically singular fit raises an exception. Neither fit rejects outliers. The default is `SlopeFit.linear`.

`low_energy_secant(omega, sigma)` instead uses the nearest strictly negative and positive frequencies (`lower`, `upper`) for the slope. The `LowEnergySecant` result gives `damping` from the sample at zero, or a linear interpolation to zero if absent. For $\Gamma=c+d\omega^2$ the latter gives $c-d\omega_-\omega_+$, not $c$. These estimates at the supplied temperature need not equal the zero-temperature limits.

`diagnose_low_energy(omega, sigma, inner, outer, z_tolerance, resolution)` compares two windows with distinct point counts. The first result is the inner fit and the reference is the outer fit. A change in $Z$ larger than `z_tolerance` is inconclusive. The damping is unresolved when its magnitude does not exceed the larger of the supplied energy resolution and the window drift. This checks stability, not the existence of a Fermi liquid.

`scan_low_energy(omega, sigma, half_widths, z_tolerance)` compares at least three intervals of strictly increasing half-width, each containing more samples than the previous one. The `LowEnergyScan` result retains all `fits`. Among consecutive triples for which the largest and smallest $Z$ differ by at most `z_tolerance`, `selected` is the fit with the largest half-width. It is absent if no triple qualifies. The choice of intervals requires a physical estimate of the low-energy regime, since broad intervals can give a second plateau. Both window diagnostics accept the optional final argument `fit`.

```python
import numpy as np
import zeleno as z

w = np.arange(-8, 9)/32
s = .3 - 3*w + 4*w**3 - 1j*(.01+w*w)
for model in (z.SlopeFit.linear, z.SlopeFit.cubic):
    scan = z.scan_low_energy(w, s, [.0625, .125, .25], .001, model)
    print([fit.z for fit in scan.fits])
    print(scan.selected.z if scan.selected else "no stable window")
```

Here only the cubic fits recover the common slope $-3$ and hence $Z=1/4$.

On a symmetric mesh the linear slope for these data is

$$
b_{\rm lin}=-3+4\frac{\sum_j\omega_j^4}{\sum_j\omega_j^2}.
$$

All sums are restricted to the fit interval. The resulting bias in $Z$ is positive and increases with the interval width. The three linear estimates are approximately $0.25083$, $0.25291$ and $0.26096$; their spread exceeds the specified tolerance of $0.001$. The synthetic data are cubic by construction. For measured data, additional coefficients can amplify noise, so a reduction of the fit residual must be assessed together with the fluctuations among statistical samples.

`suppression(energy, density, cutoff)` finds the connected region about zero where the linear interpolant is at most the cutoff. If `suppressed` in the `Suppression` result is false, the density at zero exceeds the cutoff and both crossings are absent. Otherwise a missing `left` or `right` means that no crossing occurs on that side within the supplied interval. The dependence on both threshold and broadening is needed to distinguish a gap from a pseudogap.

`spectral_distance(energy, a, b)` integrates $|A-B|$ exactly for real linear interpolants on one common mesh, splitting panels at crossings. A physical comparison requires the same temperature, broadening, basis, normalization and energy origin.

## Correlated statistical errors

In Python `jackknife(estimator, *bins)` expects independent, equally weighted bins on the first axis, paired across all inputs. It evaluates the estimator on the full means (`value`) and with each bin omitted (`replicas`). With $B$ bins, the squared `error` is

$$
\frac{B-1}{B}\sum_j |\theta_{(-j)}-\bar\theta|^2
$$

where $\bar\theta$ is the average of the replicas. For complex outputs this combines real and imaginary variances. `covariance()` gives the real covariance matrix in flattened order, all real parts followed by all imaginary parts. For long spectra this matrix can be large; it is calculated only on request.
The estimate does not include grid, truncation or broadening errors. Successive correlated Monte Carlo measurements need blocking. A sweep of discretization parameters is not automatically an ensemble of independent samples.

### Correlated measurements at different frequencies

`jackknife_mean(bins)` gives a `Jackknife` for the mean itself. The call `propagate(function, *inputs)` applies a further operation to the central values and then to each matched set of replicas. Ordinary numbers and arrays are held fixed. The function must return finite numerical values of a common shape and leave its arguments intact. An error in any replica, for example a singular Dyson solve, stops the calculation.

In the [four-bin example](../examples/fit-errors/) the bare propagator has a fixed half-width of $0.25$. The measured array has shape `(4, 7)`. Each row contains an entire frequency trace with the same random amplitude at every frequency.

```python
import numpy as np
import zeleno as z

omega = np.arange(-3, 4)/8
a = np.loadtxt("examples/fit-errors/input.dat")[:, None]
g0 = 1/(omega+.25j)
measured = 1/(omega+.25j - a*(-2*omega-1j*(.01+omega**2)))
g = z.jackknife_mean(measured)
sigma = z.propagate_dyson(g0, g, inverse=True)
fit = z.propagate_low_energy(omega, sigma, half_width=.375)
print(fit.value, fit.error, fit.covariance())
narrow = z.propagate_low_energy(omega, sigma, half_width=.25)
change = z.resolution_scan(fit, narrow=narrow)["narrow"]
print(change.shift, change.error)
```

The central self-energy here is $G_0^{-1}-\langle G\rangle^{-1}$, not the average of self-energies computed in individual bins. `inverse=False` instead computes $G$ given $G_0,\Sigma$. Both arguments may fluctuate and must have the same shape: a scalar or a vector of frequency samples, or, with Eigen and `matrix=True`, a square matrix or an array of shape $(N_\omega,d,d)$. The entire matrix enters each solve. For example, the projection onto a **fixed** orbital $v$ is `propagate(lambda a: v.conj() @ a @ v, result)`.

`propagate_transform(energy, density, frequencies)` builds the scalar continuum anew for every sample. The density, the optional exterior `coefficients` and the static `constant` may be paired results. The energy grid, evaluation frequencies and `interpolation` are fixed. Moving poles or a matrix measure require construction of the spectrum within the estimator. `propagate_low_energy` returns $[Z,c]$ with a fixed window and optional `fit`. Its covariance includes the effect of correlated fluctuations across frequencies. Choosing a different fit window for each replica can instead mix different physical estimates.

Paired results must refer to the same bins in the same order. Equal bin counts are checked but cannot establish this correspondence. Jackknife replicas are correlated and cannot themselves serve as independent measurements in another `jackknife` calculation. Near a singularity a single replica may dominate the distribution, in which case a symmetric error bar can be misleading.

### Uncertainty of the quasiparticle half-width

If the low-energy denominator is $\omega/Z+ic$, its half-width is $\gamma=Zc$. The first-order error estimate,

$$
\mathrm{Var}(\gamma)\simeq c^2\mathrm{Var}(Z)+Z^2\mathrm{Var}(c)
+2Zc\thinspace\mathrm{Cov}(Z,c),
$$

contains a covariance term that can be comparable to the two variance terms. The [paired fit](../examples/fit-errors/) gives $Z=0.34602$, $c=0.01426$ and a correlation coefficient near $-0.265$. The covariance term reduces the variance. In practice `propagate(lambda y: y[0]*y[1], fit)` uses each product directly and does not truncate its fluctuations at first order. This gives the interaction contribution $0.00493\pm0.00111$. The total half-width is $Z(0.25+c)=0.09144\pm0.01037$. Even a perfectly known bath damping contributes to the uncertainty of the width because it is multiplied by the fluctuating $Z$.

![Paired estimates of residue and damping, contours of constant total half-width and the jackknife uncertainty of that width.](figures/fit-errors.png)

### Dyson inversion in C++

For the centered half-filled atom with $U=2$ at $z=i$, the exact values are $G_0=-i$, $G=-i/2$ and $\Sigma=-i$. Three independent synthetic measurements of $G$ fluctuate about this value. Each row of `bins` contains the pair $(G_0,G)$. The estimator maps the vector of column means to a vector of observables.

```cpp
#include <zeleno/dyson.hpp>
#include <zeleno/uncertainty.hpp>
#include <iostream>

int main() {
  using namespace std::complex_literals;
  const std::vector<std::vector<zeleno::Complex>> bins{
    {-1i, -0.4i}, {-1i, -0.5i}, {-1i, -0.6i}
  };
  const auto sigma = zeleno::jackknife([](const auto &m) {
    return std::vector{zeleno::self_energy(m[0],m[1]).value};
  }, bins);
  std::cout << sigma.value[0] << ' ' << sigma.error[0] << '\n';
}
```

The mean gives $\Sigma=-i$ exactly. The three delete-one estimates of $-\mathrm{Im}\thinspace\Sigma$ are $9/11$, $1$ and $11/9$, giving an error of $0.233661$. The unequal deviations from 1 come entirely from the inversion. In the [C++ fit program](../examples/fit-errors/) each row contains all frequencies of a single measurement.

## Numerical resolution at fixed data

`resolution_scan(reference, **variants)` compares named alternatives on the same observable grid. For each it returns a `ResolutionShift` with `shift` (alternative minus reference), `maximum` (largest absolute shift) and the corresponding array `index`. With paired `Jackknife` inputs, `error` is the statistical standard error of **the difference**, with cancellations retained. For fixed data `error` is absent. Changing one parameter at a time isolates its effect. The shifts need not be statistically independent and in general cannot be added in quadrature.

### Statistical significance of the fit-interval dependence

The last line of the Python fit program compares five frequencies with seven. The window labels denote the half-widths in the same energy units as $\omega$. Each deletion removes the same entire trace from both fits. With $\delta Z=Z_{0.25}-Z_{0.375}$,

$$
\mathrm{Var}(\delta Z)=\mathrm{Var}(Z_{0.25})+\mathrm{Var}(Z_{0.375})
-2\thinspace\mathrm{Cov}(Z_{0.25},Z_{0.375}).
$$

| Observable | Window 0.375 | Window 0.25 | Shift | Paired error of shift | Error if treated as independent |
|---|---:|---:|---:|---:|---:|
| $Z$ | 0.346025 | 0.345185 | $-0.000839$ | 0.000604 | 0.056941 |
| $c$ | 0.014255 | 0.012823 | $-0.001432$ | 0.000987 | 0.004005 |

Most of the fluctuation in $Z$ is common to both windows. Treating them as independent overestimates the uncertainty of the shift by a factor of about 94. The shift itself tests the choice of window, not the distance from the exact zero-frequency slope. The shift of $Z$ is dimensionless, whereas that of $c$ has units of energy.

### Conservation of moments under binning

`bin_poles(poles, grid)` distributes a line of weight $W$ at $e\in[a,b]$ between adjacent grid points. The mesh must cover all lines. Conservation of the zeroth and first moments fixes the two weights:

$$
w_a+w_b=W,\qquad aw_a+bw_b=eW,\qquad
w_a=W\frac{b-e}{b-a},\qquad w_b=W\frac{e-a}{b-a}.
$$

The result is a discrete measure, not a density. For each positive line the change in $M_2$ is nonnegative:

$$
a^2w_a+b^2w_b-e^2W=W(e-a)(b-e)\le W(b-a)^2/4.
$$

The largest increase occurs halfway between the knots. For a normalized positive spectrum the square of the largest spacing divided by four therefore bounds the added variance. Cancellations invalidate the positivity argument for signed spectra.

A comparison before and after binning measures the effect of this discretization. If the original data are already binned, only the effect of further coarsening is accessible. Similarly, the effects of interpolation, broadening and the exterior model can be isolated at fixed knots, fixed transition data and fixed interior density, respectively.

For example, the [two sharp lines](../examples/resolution/) at $\pm0.625$ give $-\mathrm{Im}\thinspace G(i/2)=0.78049$ before processing. Gaussian broadening and tabulation give $0.91216$. Changing the Gaussian width from 0.5 to 0.65 shifts this by only $+0.00558$. The two smoothed answers agree much more closely with each other than either agrees with the known line spectrum.
