# Diagnostics and numerical reliability

## Reading a report

`diagnose_fermion(spectrum, atol=1e-8, first_moment=None, temperature=None, measured_occupation=None)` is for a canonical diagonal equilibrium propagator. It checks unit weight, nonnegative real residues and continuum density, then any supplied moment and occupation references. For linear and Steffen interpolation nonnegativity at the knots implies nonnegativity throughout each panel. Each declared pole is tested individually. Combine opposite contributions at the same energy first if they represent one physical transition.

The comparison tolerance is absolute in the units of the reported quantity. Positivity is strict; even a tiny negative input is reported. The report does not renormalize, clip or fit the data. A finite frequency window can explain a missing fraction of the spectral weight. Repeat the check with more complete data before attributing the discrepancy to a solver.

`diagnose_quench(quench, t2, atol=1e-8)` checks the unit equal-time anticommutator for a diagonal fermion. An equilibrium positivity test is marked inapplicable. For anomalous functions and general operator pairs provide the appropriate equal-time expectation instead of assuming unit weight.

Each `Finding` has `test`, `status`, `value`, `expected`, `frequency` and `note`. Absent fields are empty optionals in C++ and `None` in Python. `passed` and `failed` refer to the stated test, `inconclusive` to insufficient evidence and `not_applicable` to an unmet physical assumption. The C++ status names are `pass`, `fail`, `inconclusive` and `not_applicable`. Python `format_report(report)` makes a Markdown table; `report_dict(report)` gives a record suitable for `json.dumps`.

## Dyson equation and self-energy

For a scalar subtraction $a-b$, `cancellation` is $(|a|+|b|)/|a-b|$. A large number means that relative errors in the two terms can be greatly magnified. It is infinite for a zero result. `diagnose_cancellation(omega, results, max_cancellation)` reports the worst frequency for a list of `DysonResult` objects.

Matrix routines use full-pivoting LU decomposition. For $AX=B$, `reciprocal_condition` estimates the inverse condition number of $A$ in the matrix 1-norm. The scaled `relative_residual` is

$$
\frac{\Vert AX-B\Vert_F}{\Vert A\Vert_F\Vert X\Vert_F+\Vert B\Vert_F}.
$$

`matrix_dyson` returns `MatrixDysonResult` with these diagnostics and `value`. The matrix self-energy and bath routines return `MatrixEstimate`, which also reports `cancellation`: the sum of the Frobenius norms of the terms divided by the norm of their sum. For `matrix_self_energy` this concerns $G-G_0$; the condition and residual are the smaller reciprocal condition and larger residual of its two solves. For the other estimators the factor concerns the final combination. A matrix norm can hide a poorly resolved individual entry.

Use `diagnose_conditioning(omega, results, min_rcond, max_residual)` for matrix Dyson solves. For `MatrixEstimate` supply `max_cancellation` as the fifth argument. The report locates the worst frequency for each diagnostic independently. Use a real coordinate for each result, for example $\omega_n$ for data evaluated at $i\omega_n$. Limits are explicit: an excessive residual fails the test, while a low reciprocal condition or large cancellation makes the estimate inconclusive. An infinite cancellation factor is recorded with an absent value and an explanation.

A small residual alone does not establish accuracy. For example, subtracting two nearly equal scalar multiples of the identity can lose a bath signal even when the solve has condition number one.

### Damping before and after clipping

`scan_self_energy(omega, sigma, floor=0)` takes scalar retarded samples on an increasing real mesh. The `SelfEnergyScan` records `minimum_damping` and its `frequency` for the supplied $\Gamma=-\mathrm{Im}\thinspace\Sigma^R$. `violations` counts strictly negative damping, while `clipped` counts samples with $\Gamma$ below the nonnegative `floor`. A positive floor can change perfectly causal data.

The `raw` samples are preserved. In `corrected` the damping is $\max(\Gamma,\mathrm{floor})$; the real part is unchanged. The two scans from `compare_self_energy` use this same pointwise prescription. Inspect the signs before correction: a plot after clipping can conceal a systematic bias in the estimator. Use `spectral_self_energy` for a dispersion reconstruction from the spectral estimate.

## Matrix causality and Nambu convention

`damping(f)` returns the Hermitian matrix $\Gamma=-(F-F^\dagger)/(2i)$. For a retarded equilibrium fermionic propagator in an orthonormal basis, $\Gamma/\pi$ is the spectral matrix. A negative eigenvalue means a negative spectral weight for some linear combination of orbitals. Looking only at diagonal elements can miss this. An off-diagonal entry need not be positive.

`project_damping(f, floor=0)` returns a **new** matrix, `minimum_eigenvalue` before correction, and `correction_norm`. It holds the Hermitian part fixed and raises eigenvalues below `floor` to that value. This minimizes the Frobenius norm of the change under this pointwise bound. The input is preserved. A positive floor introduces damping. In either case verify dispersion relations and spectral moments again; an independent projection at each frequency does not enforce analyticity.

`nambu_rotate(f, phase)` assumes an even dimension $2N$, particles first, holes second. It applies $UFU^\dagger$ with $U=\mathrm{diag}(1_N,e^{i\phi}1_N)$. The particle-hole block acquires $e^{-i\phi}$. This is a basis change. Specify your spinor and permutation before comparing anomalous entries between solvers.
For example, Struktura's `nambu_self_energy` converts an input phase $\phi$ **to** its canonical basis. For particle-then-hole input that conversion corresponds to `nambu_rotate(f, -phase)`.

## Constrained spectral reconstruction

Suppose the total weight and several higher moments are known independently, but noisy spectral samples have negative weights. Use `reconstruct_spectrum(spectrum, moments, errors=[], atol=1e-11, limit=10000)` for a scalar measure. With Eigen, `reconstruct_matrix_spectrum` accepts matrix data and adds `nambu=False` before `atol`. In C++ include `<zeleno/reconstruction.hpp>` or `<zeleno/matrix_reconstruction.hpp>`.

The variables $X_j$ are the continuum densities at the knots followed by the integrated pole weights in input order. Knot positions and pole energies are fixed. Let $B_j$ denote the corresponding input and $\phi_j$ the linear hat function or unit point mass. The fit solves

$$
\min_{X_j\succeq 0}\ \sum_j\frac{\lVert X_j-B_j\rVert_F^2}{\sigma_j^2},
\qquad \sum_j X_j\int E^k\phi_j(E)\thinspace dE=M_k .
$$

Supply one to nine consecutive targets starting at $M_0$. For a canonical fermion use $M_0=1$ or the identity matrix in an orthonormal basis. A self-energy generally has a different mass. Match the energy origin and account for any omitted tails before imposing moments. `errors` gives a positive standard deviation per variable, shared by every entry of one matrix. The default assigns unit weights; in particular this assumes a numerical scale for comparing densities with integrated masses. The Frobenius norm is invariant under orbital rotations. The fit uses no inter-frequency covariance.

```python
fit = z.reconstruct_spectrum(raw, [1.,0.], errors=sd)
print(fit.chi_square, fit.max_pull, fit.moment_errors)
retarded = fit.spectrum(.1+.001j)
```

The input is preserved. `chi_square` is the minimized sum above, `max_pull` the largest individual norm divided by its error, and `moment_errors` the absolute residual norms computed from the returned spectrum. `iterations` counts projections. Positivity holds between knots by convexity. Both quadratures follow from one spectral measure, so the real part is fixed by dispersion up to a separately supplied static term. There is no fit to independent real-part data or analytic continuation from Matsubara data. Use this constraint only for positive measures; it generally fails for mixed operator pairs, commutator spectra and transient spectra.

The algorithm rescales variables by their uncertainties, orthonormalizes the moment rows and updates the moment multipliers using the residual. With scalar normalization alone it uses the slope from the currently positive weights. Each step projects onto the positive cone by discarding anti-Hermitian parts and negative eigenvalues. The final check requires $\lVert\delta M_k\rVert_F\le\mathrm{atol}\max(1,\lVert M_k\rVert_F)$ for every target. Dependent rows and provably incompatible targets raise an error. For example, on lines at $-1,0,1$ a positive measure must have $M_2\ge |M_1|$. Exhausting `limit` also raises an error; slow convergence near a boundary does not by itself prove infeasibility.

For the full redundant spinor $(d_1,\ldots,d_N,d_1^\dagger,\ldots,d_N^\dagger)^T$, `nambu=True` imposes

$$
A(E)=P A(-E)^T P,\qquad M_k=(-1)^k P M_k^T P,
\qquad P=\begin{pmatrix}0&I_N\\I_N&0\end{pmatrix}.
$$

Knots and pole energies must each be exact reflection pairs in reverse index order, with equal errors in a pair. Project the average of each pair in the common basis, then reflect the result. A reduced spinor such as $(d_\uparrow,d_\downarrow^\dagger)^T$ need not obey this relation. Use the full spinor or supply the appropriate convention outside this fit.

## Extracting moments

With Eigen, `fit_tail(z, values, count, constant=0)` determines complex coefficients in

$$
F(z)-F_\infty\simeq\sum_{k=0}^{p-1}\frac{M_k}{z^{k+1}},
\qquad p=\mathrm{count}.
$$

Pass only the desired high-frequency window and nonzero complex frequencies. The columns use powers of $\min_j |z_j|/z$, and a column-pivoted QR factorization solves the unweighted least-squares problem. The result gives `moments` and `rms_residual`. Rank deficiency raises an exception. Increase the lower cutoff and vary $p$; omit poorly determined moments. A small residual by itself gives no error bound on extrapolated coefficients.

## Low-energy scales

`low_energy(omega, sigma, half_width)` uses an unweighted fit on $|\omega|\leq h$ to the retarded self-energy:

$$
\mathrm{Re}\thinspace\Sigma=a+b\omega,\qquad
-\mathrm{Im}\thinspace\Sigma=c+d\omega^2 .
$$

The returned `z` is $Z=1/(1-b)$, `damping` is $c$, and `rms_residual` refers to the complex fit. The quasiparticle half-width in the linearized propagator is $Zc$, not $c$. The ansatz assumes a regular low-energy expansion with negligible odd damping term; avoid it at a self-energy pole. At least three samples spanning zero are required. On an irregular mesh dense regions have greater weight.

For `fit=SlopeFit.cubic` include independent quadratic and cubic terms in the **real** part. The damping model is unchanged. The numerical fit subtracts a common ordinate and uses QR factorization in $\omega/h$. A cubic requires at least four distinct samples spanning zero. A numerically singular fit raises an exception. Neither fit rejects outliers. The default is `SlopeFit.linear`.

`low_energy_secant(omega, sigma)` instead uses the nearest strictly negative and positive frequencies (`lower`, `upper`) for the slope. Its `damping` is the sample at zero, or a linear interpolation to zero if absent. For $\Gamma=c+d\omega^2$ the latter gives $c-d\omega_-\omega_+$, not $c$. These estimates at the supplied temperature need not equal the zero-temperature limits.

`diagnose_low_energy(omega, sigma, inner, outer, z_tolerance, resolution)` compares two windows with distinct point counts. The first result is the inner fit and the reference is the outer fit. A change in $Z$ larger than `z_tolerance` is inconclusive. The damping is unresolved when its magnitude does not exceed the larger of the supplied energy resolution and the window drift. This checks stability, not the existence of a Fermi liquid.

For a sequence of candidate windows use `scan_low_energy(omega, sigma, half_widths, z_tolerance)`. Give at least three strictly increasing half-widths, each selecting more samples than the previous one. The result retains all `fits`. Among consecutive triples whose maximum and minimum $Z$ differ by at most `z_tolerance`, `selected` is the fit with the largest half-width. It is absent if none qualify. Restrict the candidate widths to the physical low-energy regime: broad windows can form a second plateau. Both window diagnostics accept the optional final argument `fit`.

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

`suppression(energy, density, cutoff)` finds the connected region about zero where the linear interpolant is at most the cutoff. Inspect `suppressed` and the optional `left` and `right` crossings. A missing edge means the threshold was not crossed within the supplied interval. Repeat for decreasing thresholds and broadening widths before distinguishing a gap from a pseudogap.

`spectral_distance(energy, a, b)` integrates $|A-B|$ exactly for real linear interpolants on one common mesh, splitting panels at crossings. Compare spectra at matched temperature, broadening, basis, normalization and energy origin.

## Correlated statistical errors

In Python `jackknife(estimator, *bins)` expects independent, equally weighted bins on the first axis, paired across all inputs. It evaluates the estimator on the full means (`value`) and with each bin omitted (`replicas`). With $B$ bins, the squared `error` is

$$
\frac{B-1}{B}\sum_j |\theta_{(-j)}-\bar\theta|^2
$$

where $\bar\theta$ is the average of the replicas. For complex outputs this combines real and imaginary variances. `covariance()` gives the real covariance matrix in flattened order, all real parts followed by all imaginary parts. For long spectra this matrix can be large; it is calculated only on request.
The estimate does not include grid, truncation or broadening errors. Successive correlated Monte Carlo measurements need blocking. A sweep of discretization parameters is not automatically an ensemble of independent samples.

### Following the same bins through a calculation

`jackknife_mean(bins)` gives a `Jackknife` for the mean itself. Use `propagate(function, *inputs)` to apply another operation to the central values and then to each matched set of replicas. Ordinary numbers and arrays are held fixed. The function must return finite numerical values of a common shape and leave its arguments intact. An error in any replica, for example a singular Dyson solve, stops the calculation.

```python
# g0 is a fixed bare propagator; measured has shape (bins, frequencies).
g = z.jackknife_mean(measured)
sigma = z.propagate_dyson(g0, g, inverse=True)
fit = z.propagate_low_energy(omega, sigma, half_width=.05)
print(fit.value, fit.error, fit.covariance())
```

The central self-energy here is $G_0^{-1}-\langle G\rangle^{-1}$, not the average of self-energies computed in individual bins. `inverse=False` instead computes $G$ given $G_0,\Sigma$. Both arguments may fluctuate. Use matching shapes: one scalar or a vector of frequencies; with Eigen and `matrix=True`, one square matrix or an array of shape $(N_\omega,d,d)$. The entire matrix enters each solve. For a different operation, e.g. a projection onto a **fixed** orbital $v$, use `propagate(lambda a: v.conj() @ a @ v, result)`.

`propagate_transform(energy, density, frequencies)` builds the scalar continuum anew for every sample. The density, the optional exterior `coefficients` and the static `constant` may be paired results. The energy grid, evaluation frequencies and `interpolation` are fixed. To include moving lines or use a matrix measure, build the corresponding spectrum inside the estimator. `propagate_low_energy` returns $[Z,c]$ with a fixed window and optional `fit`. Its covariance includes the effect of correlated fluctuations across frequencies. Choosing a different fit window for each replica can instead mix different physical estimates.

Pair only results from **the same bins in the same order**. Equal bin counts are checked but cannot establish this correspondence. Do not feed replicas back into `jackknife` as independent measurements. Near singularities inspect the individual replicas: linear error bars may be misleading for a distribution dominated by one sample.

In C++ `<zeleno/uncertainty.hpp>` provides `jackknife(estimator, bins)`. Each row is a `std::vector<Complex>` holding one complete bin. The estimator takes the vector of means and returns a vector of observables. For example, with $G_0,G$ in columns zero and one:

```cpp
auto sigma = zeleno::jackknife([](const auto &m) {
  return std::vector{zeleno::self_energy(m[0],m[1]).value};
}, bins);
```

### Numerical resolution at fixed data

`resolution_scan(reference, **variants)` compares named alternatives on the same observable grid. For each it returns `shift` (alternative minus reference), `maximum` (largest absolute shift) and the corresponding array `index`. With paired `Jackknife` inputs, `error` is the statistical standard error of **the difference**, with cancellations retained. For fixed data `error` is absent. Vary one choice at a time; the individual shifts are not independent random errors to be added in quadrature.

For spectral binning, `bin_poles(poles, grid)` distributes a line of weight $W$ at $e\in[a,b]$ between adjacent grid points with weights $W(b-e)/(b-a)$ and $W(e-a)/(b-a)$. The grid must cover all lines. The result is a discrete measure conserving $M_0,M_1$ up to roundoff. For this line the change in $M_2$ is $W(e-a)(b-e)$. Compare the same observable before and after binning. Starting from already binned data measures only **additional** coarsening. Separately vary the interpolation at fixed knots, the broadening at fixed lines and the exterior density at fixed interior data. A small shift tests sensitivity to the specified variation only.
