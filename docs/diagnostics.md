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

## Matrix causality and Nambu convention

`damping(f)` returns the Hermitian matrix $\Gamma=-(F-F^\dagger)/(2i)$. For a retarded equilibrium fermionic propagator in an orthonormal basis, $\Gamma/\pi$ is the spectral matrix. A negative eigenvalue means a negative spectral weight for some linear combination of orbitals. Looking only at diagonal elements can miss this. An off-diagonal entry need not be positive.

`project_damping(f, floor=0)` returns a **new** matrix, `minimum_eigenvalue` before correction, and `correction_norm`. It holds the Hermitian part fixed and raises eigenvalues below `floor` to that value. This minimizes the Frobenius norm of the change under this pointwise bound. The input is preserved. A positive floor introduces damping. In either case verify dispersion relations and spectral moments again; an independent projection at each frequency does not enforce analyticity.

`nambu_rotate(f, phase)` assumes an even dimension $2N$, particles first, holes second. It applies $UFU^\dagger$ with $U=\mathrm{diag}(1_N,e^{i\phi}1_N)$. The particle-hole block acquires $e^{-i\phi}$. This is a basis change. Specify your spinor and permutation before comparing anomalous entries between solvers.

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

`diagnose_low_energy(omega, sigma, inner, outer, z_tolerance, resolution)` compares two windows with distinct point counts. The first result is the inner fit and the reference is the outer fit. A change in $Z$ larger than `z_tolerance` is inconclusive. The damping is unresolved when its magnitude does not exceed the larger of the supplied energy resolution and the window drift. This checks stability, not the existence of a Fermi liquid.

`suppression(energy, density, cutoff)` finds the connected region about zero where the linear interpolant is at most the cutoff. Inspect `suppressed` and the optional `left` and `right` crossings. A missing edge means the threshold was not crossed within the supplied interval. Repeat for decreasing thresholds and broadening widths before distinguishing a gap from a pseudogap.

`spectral_distance(energy, a, b)` integrates $|A-B|$ exactly for real linear interpolants on one common mesh, splitting panels at crossings. Compare spectra at matched temperature, broadening, basis, normalization and energy origin.

## Correlated statistical errors

In Python `jackknife(estimator, *bins)` expects independent, equally weighted bins on the first axis, paired across all inputs. It evaluates the estimator on the full means (`value`) and with each bin omitted (`replicas`). With $B$ bins, the squared `error` is

$$
\frac{B-1}{B}\sum_j |\theta_{(-j)}-\bar\theta|^2
$$

where $\bar\theta$ is the average of the replicas. For complex outputs this combines real and imaginary variances. `covariance()` gives the real covariance matrix in flattened order, all real parts followed by all imaginary parts. For long spectra this matrix can be large; it is calculated only on request.
The estimate does not include grid, truncation or broadening errors. Successive correlated Monte Carlo measurements need blocking. A sweep of discretization parameters is not automatically an ensemble of independent samples.
