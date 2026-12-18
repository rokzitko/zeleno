# API reference

The Python examples assume `import zeleno as z`. The corresponding C++ functions and types belong to the namespace `zeleno::`. The signatures are generated from the public headers and the Python interface built with Eigen. Each example uses the notation of the linked calculation.

Matrix operations and `fit_tail` require Eigen. The archive functions in `zeleno.triqs` require TRIQS 4. The installed configuration and version are given by `z.build_info` and `z.__version__`, respectively.

## Units and conventions

With $\hbar=k_{\rm B}=1$, frequencies, temperature, linear broadening widths, self-energy and hybridization function are expressed in the same energy unit. Times and inverse temperature $\beta$ have units of inverse energy. Relative tolerances, condition estimates and cancellation factors are dimensionless. Absolute tolerances and lower bounds on the damping have the units of the corresponding observable.

For a canonical fermion, the spectral density and the frequency-domain Green's function have dimensions of inverse energy. The time-domain Green's function and the pole residues are dimensionless, and the moment $M_n$ has dimensions of energy to the power $n$. A pole of the hybridization function has a residue with dimensions of energy squared. The coefficient $c_k$ of an exterior density multiplies $E^{-k}$ with the sign of $E$ retained; it is distinct from a spectral moment.

## Argument and return types

- `Seq[T]` denotes a sequence of elements of type `T`, normally a one-dimensional array. `Array[T]` is a NumPy vector. `Matrix` is a complex square array in the specified orbital basis. Preallocated vectors must be C-contiguous with type `complex128`. Input meshes are finite and increasing, with one value per point. Evaluation frequencies need not be ordered. The first array axis indexes the paired statistical bins, of which at least two are required.
- C++ `Complex` is `std::complex<double>`. A vector binds to a matching read-only span. Enumeration choices use `::` instead of a dot; `Status.passed` and `Status.failed` are `Status::pass` and `Status::fail`. `Report` is a vector of `Finding`. Optional values use `std::optional` or Python `None`.
- Incorrect dimensions, inconsistent meshes and invalid parameters normally raise `std::invalid_argument` (Python `ValueError`); incompatible Python types raise `TypeError`. Singular evaluations may raise `std::domain_error` (`ValueError`); failed convergence or file access may raise `std::runtime_error` (`RuntimeError`). Python file readers also propagate I/O and format errors. Physical consistency tests return diagnostic findings, including inconclusive results.

The [operation index](../examples/operations.md) lists the worked calculations that use each routine. The C++ signatures omit `inline`, namespace qualification and function bodies. Integer indices start at zero.

## Types and methods

### AdaptivePole

NRG transition with energy, logarithmic twist sensitivity and integrated spectral weight.

`energy`, `sensitivity`, `weight`.

```text
AdaptivePole(energy: float, sensitivity: float, weight: complex)
<zeleno/nrg.hpp>
```

### AdaptiveResult

Broadened inelastic spectrum on the requested mesh and unbroadened elastic weight.

`density`, `elastic`.

```text
<zeleno/nrg.hpp>
```

### AdaptiveRun

Spectrum for one twist, including discretization parameters, temperature, transition sensitivities and a separate elastic weight.

`z`, `Lambda`, `temperature`, `bandrescale`, `name`, `imaginary`, `bins`, `elastic`.

```text
AdaptiveRun(z: float, Lambda: float, temperature: float, bandrescale: float, name: str, imaginary: bool, bins: Seq[AdaptivePole], elastic: complex = 0.0)
<zeleno/nrg.hpp>
```

### AdaptiveRun.validate

Check twist metadata, spectral bins and elastic weight before adaptive broadening.

```text
AdaptiveRun.validate() -> None
<zeleno/nrg.hpp>
void validate() const
```

[Adaptive NRG](../examples/nrg-adaptive/): `runs[-1].validate()`.

### Band

Continuum on an increasing energy mesh from a to b. The array density tabulates the finite prefactor of `(E-a)**left_power` and `(b-E)**right_power`. The logarithms log((b-a)/(E-a)) and log((b-a)/(b-E)) enter with powers left_log and right_log, respectively (0, 1 or 2). The special pair power=-1, log=-2 on one edge denotes 1/[d (1+log((b-a)/d))^2] at distance d. The window restricts the support without changing the threshold energies or logarithmic scales.

`grid`, `density`, `left_power`, `right_power`, `left_log`, `right_log`, `window`, `interpolation`.

```text
Band(energy: Seq[float], density: Seq[complex], left_power: float = 0.0, right_power: float = 0.0, interpolation: Interpolation = Interpolation.linear, window: tuple[float, float] | None = None, left_log: int = 0, right_log: int = 0)
<zeleno/bands.hpp>
Band(std::vector<double> energy, std::vector<Complex> density, double left_power = 0., double right_power = 0., Interpolation interpolation = Interpolation::linear, std::optional<Interval> window = {}, int left_log = 0, int right_log = 0)
Band(std::vector<double> energy, const std::vector<double> &density, double left_power = 0., double right_power = 0., Interpolation interpolation = Interpolation::linear, std::optional<Interval> window = {}, int left_log = 0, int right_log = 0)
```

### BathSeparation

Matched inverse and self-energy poles, signed residue difference, status and optional resolved bath pole.

`inverse`, `self_energy`, `difference`, `status`, `bath`.

```text
<zeleno/bath.hpp>
```

### BlockChain

Finite block continued fraction. Hopping maps a block to the following block.

`coupling`, `onsite`, `hopping`.

```text
BlockChain(coupling: Matrix, onsite: Seq[Matrix], hopping: Seq[Matrix])
<zeleno/matrix_chain.hpp>
BlockChain(Matrix coupling, std::vector<Matrix> onsite, std::vector<Matrix> hopping)
```

### BlockChain evaluation

Evaluate the matrix continued fraction including the initial coupling.

```text
BlockChain instance(z: complex) -> Matrix
<zeleno/matrix_chain.hpp>
Matrix operator()(Complex z) const
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `chain(w)`.

### BlockChain.spectrum

Recover matrix residues from the eigenstates of the finite chain.

```text
BlockChain.spectrum() -> MatrixSpectrum
<zeleno/matrix_chain.hpp>
MatrixSpectrum spectrum() const
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `chain.spectrum()`.

### BlockChain.truncated

Keep the specified number of blocks from the coupled end.

```text
BlockChain.truncated(sites: int) -> BlockChain
<zeleno/matrix_chain.hpp>
BlockChain truncated(size_t sites) const
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `chain.truncated(1)`.

### CompletedTransform

Full complex transform and the contribution from outside the tabulated range. At a matching point where two singularities cancel, only the full transform is finite.

`value`, `exterior`.

```text
<zeleno/completion.hpp>
```

### Component

Real-time component derived from the two independent lesser and greater tables.

`lesser`, `greater`, `keldysh`, `retarded`, `advanced`.

```text
<zeleno/wigner.hpp>
```

### Compression

Centroid measure and absolute compression bounds, excluding integration and rounding errors.

`spectrum`, `bounds`, `occupation_bound`.

```text
<zeleno/compression.hpp>
```

### Contour

Scalar Keldysh data with an optional imaginary branch for correlated initial states.

`real`, `branch`.

```text
Contour(real: Keldysh, branch: ImaginaryBranch | None = None)
<zeleno/contour.hpp>
explicit Contour(Keldysh real, std::optional<ImaginaryBranch> branch = {})
```

### Conventions

Optional physical conventions as string labels. Numeric labels use the energy unit of the data. Annotated samples require matching labels for arithmetic; no automatic conversions.

`labels`.

```text
Conventions(labels: Mapping[str, str] = {})
<zeleno/conventions.hpp>
explicit Conventions(std::map<std::string,std::string> labels)
```

### Conventions.require_compatible

Raise ValueError on a differing or missing convention, including a partially annotated pair.

```text
Conventions.require_compatible(other: Conventions) -> None
<zeleno/conventions.hpp>
void require_compatible(const Conventions &other) const
```

[Sampled functions](../examples/sampled/): `c.require_compatible(restored.conventions)`.

### Convolution

Gaussian of standard deviation sigma or minus the Fermi derivative at temperature sigma.

`gaussian`, `fermi_derivative`.

```text
<zeleno/nrg.hpp>
```

### Crossover

Argument of the NRG crossover function: transition energy or observation frequency.

`peak`, `output`.

```text
<zeleno/nrg.hpp>
```

### DysonResult

Complex solution and dimensionless cancellation factor. A large factor indicates sensitivity to input errors.

`value`, `cancellation`.

```text
<zeleno/dyson.hpp>
```

### DysonSeries

Aligned one-dimensional arrays of complex solutions and cancellation factors on the input mesh.

`value`, `cancellation`.

```text
<zeleno/dyson.hpp>
```

### EstimatorComparison

Ratio and symmetric scans with the largest raw disagreement and its frequency.

`ratio`, `symmetric`, `max_difference`, `frequency`.

```text
<zeleno/estimators.hpp>
```

### Finding

One physical test with status, observed and expected values, optional frequency and diagnostic note.

`test`, `status`, `value`, `expected`, `frequency`, `note`.

```text
<zeleno/diagnostics.hpp>
```

### GF

Scalar frequency-domain Green's function: linear times z plus constant plus the transform of spectrum. Arithmetic and inversion return owning, lazy GFs. Use decompose for an explicit measure. A real frequency selects the retarded boundary.

`dimension`, `is_spectral`, `linear`, `constant`, `spectrum`.

```text
GF(spectrum: Spectrum = Spectrum(), constant: complex = 0.0, linear: complex = 0.0)
GF(constant: complex, linear: complex = 0.0)
<zeleno/gf.hpp>
explicit GF(Spectrum spectrum, std::optional<Complex> constant = {}, std::optional<Complex> linear = {})
explicit GF(Complex constant, std::optional<Complex> linear = {})
```

### GF evaluation

Evaluate at a frequency or sequence. Supplying another GF composes the two functions.

```text
GF instance(argument: GF) -> GF
GF instance(z: Seq[complex]) -> Array[complex128]
GF instance(z: complex) -> complex
<zeleno/gf.hpp>
Complex operator()(Complex z) const
std::vector<Complex> operator()(std::span<const Complex> points) const
std::vector<Complex> operator()(std::span<const double> points) const
GF operator()(const GF &argument) const
```

[Green's function algebra](../examples/gf-algebra/): `G(1j*np.pi/8)`.

### GF.adjoint

Analytic adjoint G(conj(z)) dagger. Adjoint each spectral coefficient.

```text
GF.adjoint() -> GF
<zeleno/gf.hpp>
GF adjoint() const
```

[Downfolding a dimer](../examples/matrix-downfold/): `d.adjoint()`.

### GF.decompose

Return an explicit GF with linear, constant and spectrum fields. For inverses of positive spectra, isolated gap residues carry the sign of the inverse. Also accepts causal Dyson denominators with unit slope. Supply an increasing real energy grid for linearly interpolated continua. Pure lines need no grid.

```text
GF.decompose(grid: Seq[float] = []) -> GF
<zeleno/gf.hpp>
GF decompose(std::span<const double> grid = {}) const
```

[Green's function algebra](../examples/gf-algebra/): `G.decompose()`.

### GF.decompose_adaptive

Decompose supported inverses with adaptive continuum sampling. Optional grid points seed narrow features. Scalar soft zeros are classified by their one-sided powers, with inverse lines stored separately. Tolerances control the interpolation estimate, not the pole search.

```text
GF.decompose_adaptive(grid: Seq[float] = [], atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> GF
<zeleno/gf.hpp>
GF decompose_adaptive(std::span<const double> grid = {}, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) const
```

[Gapped bands](../examples/gapped-bands/): `delta.decompose_adaptive()`.

### GF.derivative

Analytical frequency derivative, including the retarded boundary on smooth panels.

```text
GF.derivative(z: complex) -> complex
<zeleno/gf.hpp>
Complex derivative(Complex z) const
```

[Downfolding a dimer](../examples/matrix-downfold/): `d.derivative(w)`.

### GF.divided_difference

Return (G(z)-G(w))/(z-w), using the derivative at coincidence and ordered product and inverse rules.

```text
GF.divided_difference(z: complex, w: complex) -> complex
<zeleno/gf.hpp>
Complex divided_difference(Complex z, Complex w) const
```

[Downfolding a dimer](../examples/matrix-downfold/): `d.divided_difference(w, v)`.

### GF.frequency

The identity function z, in energy units.

```text
GF.frequency() -> GF
<zeleno/gf.hpp>
static GF frequency()
```

[Green's function algebra](../examples/gf-algebra/): `zl.GF.frequency()`.

### GF.high_frequency

Return the coefficients of z and 1 followed by the requested number of inverse powers starting at 1/z. Uses spectral moments and Laurent algebra. An inverse requires a nonsingular leading coefficient and may need two extra moments (highest available spectral order 32).

```text
GF.high_frequency(moments: int = 2) -> list[complex]
<zeleno/gf.hpp>
std::vector<Complex> high_frequency(unsigned moments = 2) const
```

[Green's function algebra](../examples/gf-algebra/): `bath.high_frequency(1)`.

### GF.inverse

Return a lazy frequency-domain inverse. Singular arguments fail at evaluation. Matrix inversion solves for the full inverse in the original basis.

```text
GF.inverse() -> GF
<zeleno/gf.hpp>
GF inverse() const
```

[Green's function algebra](../examples/gf-algebra/): `local.inverse()`.

### GF.reflected

Return G(-z) off axis. Real input selects the upper rim of the new function.

```text
GF.reflected() -> GF
<zeleno/gf.hpp>
GF reflected() const
```

[Downfolding a dimer](../examples/matrix-downfold/): `d.reflected()`.

### GF.to_iw

Sample both signs of count Matsubara pairs, and zero once for bosons, at inverse temperature beta.

```text
GF.to_iw(count: int, beta: float, statistics: Statistics = Statistics.fermion) -> MatsubaraGF
<zeleno/gf.hpp>
MatsubaraGF to_iw(int count, double beta, Statistics statistics = Statistics::fermion) const
```

[Green's function algebra](../examples/gf-algebra/): `G.to_iw(4, beta=8)`.

### GF.to_real

Sample at omega + i eta on an increasing real mesh and retain the nonnegative offset.

```text
GF.to_real(omega: Seq[float], eta: float = 0.0, statistics: Statistics = Statistics.fermion) -> RealFrequencyGF
<zeleno/gf.hpp>
RealFrequencyGF to_real(std::vector<double> omega, double eta = 0., Statistics statistics = Statistics::fermion) const
```

[Green's function algebra](../examples/gf-algebra/): `G.to_real([-1, 0, 1], eta=0.125)`.

### ImaginaryBranch

Initial correlations on M imaginary times: right N by M, left M by N, vertical M by M in contour units i times Matsubara G, and M opposite diagonal limits.

`tau`, `right`, `left`, `vertical`, `minus`.

```text
ImaginaryBranch(tau: Seq[float], right: Seq[Seq[complex]], left: Seq[Seq[complex]], vertical: Seq[Seq[complex]], minus: Seq[complex])
<zeleno/contour.hpp>
```

### ImaginaryTimeGF

Scalar imaginary-time samples on an increasing, possibly irregular mesh including one-sided endpoints at zero and beta.

`values`, `conventions`, `statistics`, `beta`, `tau`.

```text
ImaginaryTimeGF(tau: Seq[float], values: Seq[complex], beta: float, statistics: Statistics = Statistics.fermion, conventions: Conventions = Conventions({}))
<zeleno/samples.hpp>
ImaginaryTimeGF(std::vector<double> tau, std::vector<Complex> values, double beta, Statistics statistics = Statistics::fermion, Conventions conventions = {})
```

### ImaginaryTimeGF.to_iw

Fourier transform the linear time interpolant at count pairs of opposite Matsubara frequencies and, for bosons, at zero frequency.

```text
ImaginaryTimeGF.to_iw(count: int) -> MatsubaraGF
<zeleno/samples.hpp>
MatsubaraGF to_iw(int count) const
```

[Sampled functions](../examples/sampled/): `restored.to_iw(64)`.

### Interpolation

Linear segments or shape-preserving Steffen cubics for scalar densities.

`linear`, `steffen`.

```text
<zeleno/interpolation.hpp>
```

### InverseZero

Soft zero with one-sided input exponents, coefficients and positive inverse pole weight.

`energy`, `weight`, `left_power`, `right_power`, `left_coefficient`, `right_coefficient`.

```text
<zeleno/zeros.hpp>
```

### Jackknife

Full estimate, paired delete-one replicas (bin axis first) and componentwise standard errors.

```text
Jackknife(value: Array, replicas: Array, error: Array) -> None
<zeleno/uncertainty.hpp>
```

### Jackknife.covariance

Real covariance; flattened real components followed by imaginary ones.

```text
Jackknife.covariance() -> Array
<zeleno/uncertainty.hpp>
```

[Bath pole from paired bins](../examples/bath-pole/): `pole.covariance()`.

### JacobiChain

Finite Jacobi continued fraction with positive mass, real onsite energies and positive nearest-neighbor hoppings.

`mass`, `onsite`, `hopping`.

```text
JacobiChain(mass: float, onsite: Seq[float], hopping: Seq[float])
<zeleno/discretization.hpp>
JacobiChain(double mass, std::vector<double> onsite, std::vector<double> hopping)
```

### JacobiChain evaluation

Evaluate the continued fraction at one frequency, including its mass.

```text
JacobiChain instance(z: complex) -> complex
<zeleno/discretization.hpp>
Complex operator()(Complex z) const
```

[From bath levels to a chain](../examples/bath-chain/): `chain(1j)`.

### JacobiChain.spectrum

Recover the spectral lines by tridiagonal diagonalization.

```text
JacobiChain.spectrum() -> Spectrum
<zeleno/discretization.hpp>
Spectrum spectrum() const
```

[From bath levels to a chain](../examples/bath-chain/): `chain.spectrum()`.

### JacobiChain.truncated

Keep a positive number of sites from the coupled end.

```text
JacobiChain.truncated(sites: int) -> JacobiChain
<zeleno/discretization.hpp>
JacobiChain truncated(size_t sites) const
```

[From bath levels to a chain](../examples/bath-chain/): `chain.truncated(2)`.

### KKEndpoint

Physical boundary value or endpoint-only subtraction of the full endpoint ordinate.

`physical`, `subtracted`.

```text
<zeleno/hilbert.hpp>
```

### Keldysh

Scalar lesser and greater correlations on a common N by N real-time mesh in first-time, second-time order.

`times`, `statistics`.

```text
Keldysh(times: Seq[float], lesser: Seq[Seq[complex]], greater: Seq[Seq[complex]], statistics: Statistics = Statistics.fermion)
<zeleno/wigner.hpp>
Keldysh(std::vector<double> times, std::vector<std::vector<Complex>> lesser, std::vector<std::vector<Complex>> greater, Statistics statistics = Statistics::fermion)
```

### Keldysh evaluation

Read a component at zero-based indices (i,j) on the real-time mesh.

```text
Keldysh instance(component: Component, i: int, j: int) -> complex
<zeleno/wigner.hpp>
Complex operator()(Component component, size_t i, size_t j) const
```

[Hubbard interaction quench](../examples/contour/): `full.real(z.Component.lesser,n,0)`.

### Keldysh.occupation

Extract the equal-time occupation from the lesser component at mesh index i using the stored statistics.

```text
Keldysh.occupation(i: int) -> complex
<zeleno/wigner.hpp>
Complex occupation(size_t i) const
```

[Wigner transform after a quench](../examples/wigner/): `data.occupation(i)`.

### Keldysh.wigner_trace

Interpolate at fixed center time and return a relative-time trace over the available domain.

```text
Keldysh.wigner_trace(component: Component, center: float) -> RelativeTime
<zeleno/wigner.hpp>
RelativeTime wigner_trace(Component component, double center) const
```

[Wigner transform after a quench](../examples/wigner/): `data.wigner_trace(z.Component.retarded, center)`.

### Kernel

Normalized line shapes; log_gaussian uses a dimensionless width and preserves sign of energy.

`gaussian`, `log_gaussian`, `lorentzian`.

```text
<zeleno/broaden.hpp>
```

### KramersKronigPlan

Cached dispersion relation for signed Im F and optional masses equal to -pi times real pole residues.

```text
KramersKronigPlan(imaginary: Spectrum)
KramersKronigPlan(energy: Seq[float], imaginary: Seq[float], interpolation: Interpolation = Interpolation.linear, signed_poles: Seq[Pole] = [])
<zeleno/batch.hpp>
explicit KramersKronigPlan(Spectrum imaginary)
KramersKronigPlan(std::vector<double> energy, std::vector<double> imaginary, Interpolation interpolation = Interpolation::linear, std::vector<Pole> signed_poles = {})
```

### KramersKronigPlan.evaluate

Recover the real part from signed imaginary samples with an additive static constant. The endpoint convention matches kramers_kronig.

```text
KramersKronigPlan.evaluate(omega: Seq[float], constant: float = 0.0, workers: int = 1, endpoint: KKEndpoint = KKEndpoint.physical) -> Array[float64]
<zeleno/batch.hpp>
std::vector<double> evaluate(std::span<const double> omega, double constant = 0., size_t workers = 1, KKEndpoint endpoint = KKEndpoint::physical) const
```

[Batched propagators](../examples/batch/): `signed.evaluate(w[eta == 0])`.

### LehmannResult

Transition spectrum and the separate equal-energy bosonic correlation before the overall minus sign.

`spectrum`, `static_weight`.

```text
<zeleno/lehmann.hpp>
```

### LowEnergy

Window half-width, point count, residue Z, zero-frequency damping and RMS fit residual in energy units.

`half_width`, `points`, `z`, `damping`, `rms_residual`.

```text
<zeleno/analysis.hpp>
```

### LowEnergyScan

Fits for every width and the widest end of a stable three-window sequence, or None.

`fits`, `selected`.

```text
<zeleno/analysis.hpp>
```

### LowEnergySecant

Bracketing frequencies, secant residue and measured or interpolated damping at zero.

`lower`, `upper`, `z`, `damping`.

```text
<zeleno/analysis.hpp>
```

### MatrixBand

Continuum on an increasing energy mesh from a to b. The array density tabulates the finite prefactor of `(E-a)**left_power` and `(b-E)**right_power`. The logarithms log((b-a)/(E-a)) and log((b-a)/(b-E)) enter with powers left_log and right_log, respectively (0, 1 or 2). The special pair power=-1, log=-2 on one edge denotes 1/[d (1+log((b-a)/d))^2] at distance d. The window restricts the support without changing the threshold energies or logarithmic scales.

`grid`, `density`, `left_power`, `right_power`, `left_log`, `right_log`, `window`, `interpolation`.

```text
MatrixBand(energy: Seq[float], density: Seq[Matrix], left_power: float = 0.0, right_power: float = 0.0, window: tuple[float, float] | None = None, left_log: int = 0, right_log: int = 0)
<zeleno/matrix_spectrum.hpp>
MatrixBand(std::vector<double> energy, std::vector<Matrix> density, double left_power = 0., double right_power = 0., std::optional<Interval> window = {}, int left_log = 0, int right_log = 0)
```

### MatrixBathSeparation

Inverse and self-energy residues in the same basis, their difference, status and resolved bath contribution if any.

`inverse`, `self_energy`, `difference`, `status`, `bath`.

```text
<zeleno/matrix_spectrum.hpp>
```

### MatrixCompletedTransform

Full matrix transform and separate exterior term when finite in isolation.

`value`, `exterior`.

```text
<zeleno/matrix_spectrum.hpp>
```

### MatrixDysonResult

Matrix propagator, reciprocal condition estimate, relative residual and cancellation in I - g0 sigma.

`value`, `reciprocal_condition`, `relative_residual`, `cancellation`.

```text
<zeleno/matrix.hpp>
```

### MatrixEstimate

Matrix result with reciprocal condition, relative solve residual and cancellation factor.

`value`, `reciprocal_condition`, `relative_residual`, `cancellation`.

```text
<zeleno/matrix.hpp>
```

### MatrixGF

Square matrix Green's function in a common orbital basis. Constant and linear coefficients are matrices. Scalar shifts multiply the identity. Matrix coefficients default to zero.

`dimension`, `is_spectral`, `linear`, `constant`, `spectrum`.

```text
MatrixGF(spectrum: MatrixSpectrum, constant: Matrix | None = None, linear: Matrix | None = None)
MatrixGF(constant: Matrix, linear: Matrix | None = None)
<zeleno/matrix_gf.hpp>
explicit MatrixGF(MatrixSpectrum spectrum, std::optional<Matrix> constant = {}, std::optional<Matrix> linear = {})
explicit MatrixGF(Matrix constant, std::optional<Matrix> linear = {})
```

### MatrixGF evaluation

Evaluate at one frequency or an array of frequencies. The frequency index comes first.

```text
MatrixGF instance(z: Seq[complex]) -> Array[Matrix]
MatrixGF instance(z: complex) -> Matrix
<zeleno/matrix_gf.hpp>
Matrix operator()(Complex z) const
std::vector<Matrix> operator()(std::span<const Complex> points) const
std::vector<Matrix> operator()(std::span<const double> points) const
```

[Two-orbital DMFT](../examples/matrix-dmft/): `G(iw)`.

### MatrixGF.adjoint

Analytic adjoint G(conj(z)) dagger. Adjoint each spectral coefficient.

```text
MatrixGF.adjoint() -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF adjoint() const
```

[Downfolding a dimer](../examples/matrix-downfold/): `g.adjoint()`.

### MatrixGF.decompose

Return an explicit GF with linear, constant and spectrum fields. For inverses of positive spectra, isolated gap residues carry the sign of the inverse. Also accepts causal Dyson denominators with unit slope. Supply an increasing real energy grid for linearly interpolated continua. Pure lines need no grid.

```text
MatrixGF.decompose(grid: Seq[float] = []) -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF decompose(std::span<const double> grid = {}) const
```

[Two-orbital DMFT](../examples/matrix-dmft/): `G.decompose()`.

### MatrixGF.decompose_adaptive

Decompose supported inverses with adaptive continuum sampling. Optional grid points seed narrow features. Scalar soft zeros are classified by their one-sided powers, with inverse lines stored separately. Tolerances control the interpolation estimate, not the pole search.

```text
MatrixGF.decompose_adaptive(grid: Seq[float] = [], atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF decompose_adaptive(std::span<const double> grid = {}, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) const
```

[Orbital Lehmann representation](../examples/matrix-lehmann/): `z.MatrixGF(s).inverse().decompose_adaptive()`.

### MatrixGF.derivative

Analytical frequency derivative, including the retarded boundary on smooth panels.

```text
MatrixGF.derivative(z: complex) -> Matrix
<zeleno/matrix_gf.hpp>
Matrix derivative(Complex z) const
```

[Downfolding a dimer](../examples/matrix-downfold/): `g.derivative(w)`.

### MatrixGF.divided_difference

Return (G(z)-G(w))/(z-w), using the derivative at coincidence and ordered product and inverse rules.

```text
MatrixGF.divided_difference(z: complex, w: complex) -> Matrix
<zeleno/matrix_gf.hpp>
Matrix divided_difference(Complex z, Complex w) const
```

[Downfolding a dimer](../examples/matrix-downfold/): `g.divided_difference(w,v)`.

### MatrixGF.frequency

Return z times the identity in the given orbital dimension.

```text
MatrixGF.frequency(dimension: int) -> MatrixGF
<zeleno/matrix_gf.hpp>
static MatrixGF frequency(int dimension)
```

[Two-orbital DMFT](../examples/matrix-dmft/): `zl.MatrixGF.frequency(2)`.

### MatrixGF.high_frequency

Return the coefficients of z and 1 followed by the requested number of inverse powers starting at 1/z. Uses spectral moments and Laurent algebra. An inverse requires a nonsingular leading coefficient and may need two extra moments (highest available spectral order 32).

```text
MatrixGF.high_frequency(moments: int = 2) -> list[Matrix]
<zeleno/matrix_gf.hpp>
std::vector<Matrix> high_frequency(unsigned moments = 2) const
```

[Two-orbital DMFT](../examples/matrix-dmft/): `Delta.high_frequency(1)`.

### MatrixGF.inverse

Return a lazy frequency-domain inverse. Singular arguments fail at evaluation. Matrix inversion solves for the full inverse in the original basis.

```text
MatrixGF.inverse() -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF inverse() const
```

[Two-orbital DMFT](../examples/matrix-dmft/): `G.inverse()`.

### MatrixGF.project

Return U dagger G U. Orthogonal columns of unit norm select or rotate orbitals.

```text
MatrixGF.project(basis: Matrix) -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF project(const Matrix &u) const
```

[Downfolding a dimer](../examples/matrix-downfold/): `g.project(np.array([[1.0], [0.0]]))`.

### MatrixGF.reflected

Return G(-z) off axis. Real input selects the upper rim of the new function.

```text
MatrixGF.reflected() -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF reflected() const
```

[Downfolding a dimer](../examples/matrix-downfold/): `g.reflected()`.

### MatrixGF.schur_complement

Eliminate complementary orbitals D to obtain A - B D^-1 C in the given zero-based order.

```text
MatrixGF.schur_complement(keep: Seq[int]) -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF schur_complement(std::span<const int> keep) const
```

[Downfolding a dimer](../examples/matrix-downfold/): `den.schur_complement([0])`.

### MatrixGF.transpose

Transpose in orbital space without conjugating frequency or coefficients.

```text
MatrixGF.transpose() -> MatrixGF
<zeleno/matrix_gf.hpp>
MatrixGF transpose() const
```

[Downfolding a dimer](../examples/matrix-downfold/): `g.transpose()`.

### MatrixLehmannResult

Matrix of transition measures and the separate equal-energy bosonic correlation matrix.

`spectrum`, `static_weight`.

```text
<zeleno/matrix_lehmann.hpp>
```

### MatrixPole

Discrete level with a square complex matrix residue in the supplied basis.

`energy`, `weight`.

```text
MatrixPole(energy: float, weight: Matrix)
<zeleno/matrix_spectrum.hpp>
```

### MatrixReconstruction

Positive matrix fit, iterations, weighted deviations and moment errors in the input basis.

`spectrum`, `iterations`, `chi_square`, `max_pull`, `moment_errors`.

```text
<zeleno/matrix_reconstruction.hpp>
```

### MatrixSpectrum

Matrix-valued spectral density and pole residues in a common orbital basis. Linear interpolation preserves positive semidefiniteness and commutes with orbital rotations.

`bands`, `dimension`, `grid`, `density`, `poles`.

```text
MatrixSpectrum(energy: Seq[float] = [], density: Seq[Matrix] = [], poles: Seq[MatrixPole] = [])
<zeleno/matrix_spectrum.hpp>
explicit MatrixSpectrum(std::vector<double> x = {}, std::vector<Matrix> density = {}, std::vector<MatrixPole> poles = {})
```

### MatrixSpectrum evaluation

Evaluate the matrix spectral integral elementwise in the stored orbital basis at a single complex argument.

```text
MatrixSpectrum instance(z: complex) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix operator()(Complex z) const
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `d(w)`.

### MatrixSpectrum.boson_time

Evaluate the bosonic Green's function from the commutator spectrum and subtract static_weight. A band crossing zero requires a knot of vanishing density there.

```text
MatrixSpectrum.boson_time(tau: float, beta: float, static_weight: Matrix | None = None, atol: float = 1e-11) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix boson_time(double tau, double beta, const std::optional<Matrix> &static_weight = {}, double atol = 1e-11) const
```

[Matrix completion](../examples/matrix-thermal/): `boson.boson_time(beta / 2, beta)`.

### MatrixSpectrum.broadened

Evaluate the spectral density after convolution with a Lorentzian of positive half-width.

```text
MatrixSpectrum.broadened(energy: float, width: float) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix broadened(double energy, double width) const
```

[Nambu sum rules](../examples/matrix-subgap/): `crossing.broadened(0, 0.1)`.

### MatrixSpectrum.continuum

Evaluate the continuous part of the spectral density, including all threshold factors. Evaluation at a divergent edge raises an exception.

```text
MatrixSpectrum.continuum(energy: float) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix continuum(double e) const
```

[Matrix completion](../examples/matrix-thermal/): `fermion.continuum(0)`.

### MatrixSpectrum.continuum_gaps

Bounded gaps of the continua, ignoring discrete levels.

```text
MatrixSpectrum.continuum_gaps() -> list[tuple[float, float]]
<zeleno/matrix_spectrum.hpp>
std::vector<Interval> continuum_gaps() const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.continuum_gaps()`.

### MatrixSpectrum.continuum_support

Merged support of nonzero continuum panels alone.

```text
MatrixSpectrum.continuum_support() -> list[tuple[float, float]]
<zeleno/matrix_spectrum.hpp>
std::vector<Interval> continuum_support() const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.continuum_support()`.

### MatrixSpectrum.continuum_weight

Integrate only the continua on [lower, upper).

```text
MatrixSpectrum.continuum_weight(lower: float, upper: float) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix continuum_weight(double a, double b) const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.continuum_weight(0, b)`.

### MatrixSpectrum.element

Extract the scalar spectral measure of matrix entry (i,j), including complex off-diagonal residues.

```text
MatrixSpectrum.element(i: int, j: int) -> Spectrum
<zeleno/matrix_spectrum.hpp>
Spectrum element(Eigen::Index i, Eigen::Index j) const
```

[Matrix completion](../examples/matrix-thermal/): `boson.element(0, 1)`.

### MatrixSpectrum.from_bands

Sum matrix continua and residues in one basis. Supply dimension for an empty measure.

```text
MatrixSpectrum.from_bands(bands: Seq[MatrixBand], poles: Seq[MatrixPole] = [], dimension: int = 0) -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
static MatrixSpectrum from_bands(std::vector<MatrixBand> bands, std::vector<MatrixPole> poles = {}, Eigen::Index dimension = 0)
```

[Andreev bound states](../examples/matrix-andreev/): `z.MatrixSpectrum.from_bands([z.MatrixBand(x, y, -0.5, -0.5)])`.

### MatrixSpectrum.gaps

Bounded open gaps between support components, split at discrete lines.

```text
MatrixSpectrum.gaps() -> list[tuple[float, float]]
<zeleno/matrix_spectrum.hpp>
std::vector<Interval> gaps() const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.gaps()`.

### MatrixSpectrum.imaginary_time

Evaluate the fermionic Green's function for 0 <= tau <= beta at inverse temperature beta. Endpoint values are one-sided; atol is the absolute integration tolerance.

```text
MatrixSpectrum.imaginary_time(tau: float, beta: float, atol: float = 1e-11) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix imaginary_time(double tau, double beta, double atol = 1e-11) const
```

[Matrix completion](../examples/matrix-thermal/): `fermion.imaginary_time(beta, beta)`.

### MatrixSpectrum.integrate

Integrate a scalar kernel times a matrix measure to componentwise absolute tolerance.

```text
MatrixSpectrum.integrate(kernel: Callable, cuts: Seq[float] = [], atol: float = 1e-11) -> Matrix
<zeleno/matrix_spectrum.hpp>
template<class Kernel> Matrix integrate(const Kernel &kernel, std::vector<double> cuts = {}, double atol = 1e-11) const
```

[Orbital Lehmann representation](../examples/matrix-lehmann/): `s.integrate(lambda e: z.fermi(e, 1 / beta))`.

### MatrixSpectrum.merge_poles

Sum the residues of levels within an absolute tolerance of the lowest energy in each group. The combined pole lies at that energy.

```text
MatrixSpectrum.merge_poles(tolerance: float = 0.0) -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum merge_poles(double tolerance = 0.) const
```

[Nambu sum rules](../examples/matrix-subgap/): `(zero + zero.particle_hole()).merge_poles()`.

### MatrixSpectrum.moment

Integrate `E**n` over the continuum and discrete poles. The zeroth moment is the total spectral weight.

```text
MatrixSpectrum.moment(n: int) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix moment(unsigned n) const
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `s.moment(k)`.

### MatrixSpectrum.moment_about

Integrate `(E-origin)**n` directly against the continuum and discrete lines.

```text
MatrixSpectrum.moment_about(n: int, origin: float) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix moment_about(unsigned n, double origin) const
```

[Matrix completion](../examples/matrix-thermal/): `fermion.moment_about(2, 0.0)`.

### MatrixSpectrum.nambu_rotated

Apply nambu_rotate to each matrix density and residue.

```text
MatrixSpectrum.nambu_rotated(phase: float) -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum nambu_rotated(double phase) const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.nambu_rotated(np.pi / 2)`.

### MatrixSpectrum.occupation

Integrate the Fermi factor against the full measure at nonnegative temperature. For a canonical diagonal element this is occupation per spin.

```text
MatrixSpectrum.occupation(temperature: float, atol: float = 1e-11) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix occupation(double temperature, double atol = 1e-11) const
```

[Matrix completion](../examples/matrix-thermal/): `fermion.occupation(1 / beta)`.

### MatrixSpectrum.only_poles

Return the discrete part without broadening.

```text
MatrixSpectrum.only_poles() -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum only_poles() const
```

[Nambu sum rules](../examples/matrix-subgap/): `right.only_poles()`.

### MatrixSpectrum.particle_hole

Reflect energies and transpose with particle and hole blocks exchanged in the full Nambu basis.

```text
MatrixSpectrum.particle_hole() -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum particle_hole() const
```

[Nambu sum rules](../examples/matrix-subgap/): `zero.particle_hole()`.

### MatrixSpectrum.pole_weight

Sum residues on [lower, upper).

```text
MatrixSpectrum.pole_weight(lower: float, upper: float) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix pole_weight(double a, double b) const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.pole_weight(0, a)`.

### MatrixSpectrum.poles_in

Select lines in [lower, upper) in input order.

```text
MatrixSpectrum.poles_in(lower: float, upper: float) -> list[MatrixPole]
<zeleno/matrix_spectrum.hpp>
std::vector<MatrixPole> poles_in(double a, double b) const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.poles_in(lo, hi)`.

### MatrixSpectrum.reflected

Reflect all energies through zero, leaving residues unchanged.

```text
MatrixSpectrum.reflected() -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum reflected() const
```

[Andreev bound states](../examples/matrix-andreev/): `lead(-1).reflected()`.

### MatrixSpectrum.restrict

Restrict the spectrum to [lower, upper) with the original interpolant.

```text
MatrixSpectrum.restrict(lower: float, upper: float) -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum restrict(double a, double b) const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.restrict(-b, 0)`.

### MatrixSpectrum.shifted

Translate all energies by offset.

```text
MatrixSpectrum.shifted(offset: float) -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum shifted(double offset) const
```

[Nambu sum rules](../examples/matrix-subgap/): `right.only_poles().shifted(-e)`.

### MatrixSpectrum.support

Merged closed support of nonzero components, including isolated levels.

```text
MatrixSpectrum.support() -> list[tuple[float, float]]
<zeleno/matrix_spectrum.hpp>
std::vector<Interval> support() const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.support()`.

### MatrixSpectrum.weight

Integrate the full measure on [lower, upper).

```text
MatrixSpectrum.weight(lower: float, upper: float) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix weight(double a, double b) const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.weight(lo, hi)`.

### MatrixSpectrum.without_poles

Return the continuum part, retaining the individual meshes.

```text
MatrixSpectrum.without_poles() -> MatrixSpectrum
<zeleno/matrix_spectrum.hpp>
MatrixSpectrum without_poles() const
```

[Nambu sum rules](../examples/matrix-subgap/): `s.without_poles()`.

### MatrixStar

Independent real bath levels, one complex coupling row per level.

`energies`, `coupling`.

```text
MatrixStar(energies: Seq[float], coupling: Matrix)
<zeleno/matrix_chain.hpp>
MatrixStar(std::vector<double> energies, Matrix coupling)
```

### MatrixStar evaluation

Evaluate V dagger (z-E)^-1 V.

```text
MatrixStar instance(z: complex) -> Matrix
<zeleno/matrix_chain.hpp>
Matrix operator()(Complex z) const
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `star(w)`.

### MatrixStar.spectrum

Combine the residues of exactly degenerate levels.

```text
MatrixStar.spectrum() -> MatrixSpectrum
<zeleno/matrix_chain.hpp>
MatrixSpectrum spectrum() const
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `star.spectrum()`.

### MatsubaraGF

Scalar Green's function on the full Matsubara mesh. The real input frequencies are checked against the theoretical values at beta and replaced by them. The positive_conjugate layout assumes that opposite frequencies give complex conjugates.

`values`, `conventions`, `statistics`, `omega`, `cancellation`, `beta`, `conjugation_imposed`.

```text
MatsubaraGF(omega: Seq[float], values: Seq[complex], beta: float, statistics: Statistics = Statistics.fermion, layout: MatsubaraLayout = MatsubaraLayout.full, rtol: float = 1e-10, conventions: Conventions = Conventions({}))
<zeleno/samples.hpp>
MatsubaraGF(std::span<const double> omega, std::span<const Complex> values, double beta, Statistics statistics = Statistics::fermion, MatsubaraLayout layout = MatsubaraLayout::full, double rtol = 1e-10, Conventions conventions = {})
```

### MatsubaraGF.dyson

Return the dressed propagator on the same mesh with pointwise cancellation factors. Statistics, coordinates and offset or beta must match.

```text
MatsubaraGF.dyson(sigma: MatsubaraGF) -> MatsubaraGF
<zeleno/samples.hpp>
MatsubaraGF dyson(const MatsubaraGF &sigma) const
```

[Sampled functions](../examples/sampled/): `g0.dyson(z.MatsubaraGF(iw.imag,.25/iw,8,conventions=c))`.

### MatsubaraGF.inverse

Return pointwise reciprocals with the same mesh and physical metadata. A zero sample raises ValueError with its index. The reciprocal is taken in frequency space.

```text
MatsubaraGF.inverse() -> MatsubaraGF
<zeleno/samples.hpp>
MatsubaraGF inverse() const
```

[Sampled functions](../examples/sampled/): `gi.inverse()`.

### MatsubaraGF.self_energy

Extract the self-energy and cancellation factors from the bare propagator and the interacting propagator g on the same frequency mesh.

```text
MatsubaraGF.self_energy(g: MatsubaraGF) -> MatsubaraGF
<zeleno/samples.hpp>
MatsubaraGF self_energy(const MatsubaraGF &g) const
```

[Sampled functions](../examples/sampled/): `g0.self_energy(gi)`.

### MatsubaraGF.to_tau

Invert the full Fourier series on a grid spanning [0,beta]. Supply moments starting at M0 to restore omitted inverse-frequency powers. The default is the raw truncated sum.

```text
MatsubaraGF.to_tau(tau: Seq[float], moments: Seq[complex] = [], atol: float = 1e-12) -> ImaginaryTimeGF
<zeleno/samples.hpp>
ImaginaryTimeGF to_tau(std::vector<double> tau, std::span<const Complex> moments = {}, double atol = 1e-12) const
```

[Sampled functions](../examples/sampled/): `gi.to_tau(np.linspace(0, 8, 513), [1, 0, 0.25, 0])`.

### MatsubaraLayout

Full ordered mesh or nonnegative frequencies with explicit scalar conjugation.

`full`, `positive_conjugate`.

```text
<zeleno/fourier.hpp>
```

### NRGSpectrum

Alternative ordinary and adaptive views of the same NRG spectral weight.

```text
NRGSpectrum(name: str, averaged_runs: int, imaginary: bool, run: tuple[float, float, float, float] | None, ordinary: Spectrum, adaptive: AdaptiveRun | None) -> None
```

### PeakInterval

Density at zero and optional left and right crossing energies of its central peak.

`height`, `left`, `right`.

```text
<zeleno/analysis.hpp>
```

### PickDisk

Center and radius in complex sample units of the disk from the joint mass and frequency test.

`center`, `radius`.

```text
<zeleno/causality.hpp>
```

### PickWitness

Unit direction, complex coefficients, quadratic form, input bound, numerical tolerance and status for one scalar Pick inequality. The form is the real part of the coefficient dot product with the samples, without conjugation.

`direction`, `coefficients`, `value`, `bound`, `tolerance`, `status`.

```text
<zeleno/causality.hpp>
```

### Pole

Discrete transition at a real energy. Its residue is the integrated spectral weight, which may be complex.

`energy`, `weight`.

```text
Pole(energy: float, weight: complex)
<zeleno/spectrum.hpp>
```

### PoleStatus

Classification of a candidate bath residue after removing local self-energy contributions.

`resolved`, `cancelled`, `unresolved`, `inconsistent`.

```text
<zeleno/bath.hpp>
```

### PowerBand

Integrable power-law density from edge to end, normalized to the specified integrated weight. Exponent must exceed -1.

```text
PowerBand(edge: float, end: float, exponent: float, weight: complex = 1.0)
<zeleno/power_band.hpp>
PowerBand(double edge, double end, double exponent, Complex weight = 1.)
```

### PowerBand evaluation

Integrate the power-law band at one complex frequency to absolute tolerance atol, using the retarded boundary on the real axis.

```text
PowerBand instance(z: complex, atol: float = 1e-11) -> complex
<zeleno/power_band.hpp>
Complex operator()(Complex z, double atol = 1e-11) const
```

[Thermal kernels](../examples/thermal-edge/): `edge(.25)`.

### PowerBand.as_band

Return this normalized power law as an independent continuum component.

```text
PowerBand.as_band() -> Band
<zeleno/power_band.hpp>
Band as_band() const
```

[Superconducting heterostructure](../examples/heterostructure/): `edge.as_band()`.

### PowerBand.continuum

Evaluate the power-law density at the specified energy.

```text
PowerBand.continuum(energy: float) -> complex
<zeleno/power_band.hpp>
Complex continuum(double e) const
```

[Thermal kernels](../examples/thermal-edge/): `edge.continuum(0.25)`.

### PowerBand.imaginary_time

Evaluate the fermionic Green's function for 0 <= tau <= beta at inverse temperature beta. Endpoint values are one-sided; atol is the absolute integration tolerance.

```text
PowerBand.imaginary_time(tau: float, beta: float, atol: float = 1e-11) -> complex
<zeleno/power_band.hpp>
Complex imaginary_time(double tau, double beta, double atol = 1e-11) const
```

[Thermal kernels](../examples/thermal-edge/): `edge.imaginary_time(beta, beta)`.

### PowerBand.moment

Return the nth moment of the power-law band. The zeroth moment is its integrated weight.

```text
PowerBand.moment(n: int) -> complex
<zeleno/power_band.hpp>
Complex moment(unsigned n) const
```

[Thermal kernels](../examples/thermal-edge/): `edge.moment(0)`.

### PowerBand.occupation

Integrate the Fermi factor against the full measure at nonnegative temperature. For a canonical diagonal element this is occupation per spin.

```text
PowerBand.occupation(temperature: float, atol: float = 1e-11) -> complex
<zeleno/power_band.hpp>
Complex occupation(double temperature, double atol = 1e-11) const
```

[Thermal kernels](../examples/thermal-edge/): `edge.occupation(1 / beta)`.

### Projection

Corrected matrix, original minimum damping eigenvalue and norm of the change.

`value`, `minimum_eigenvalue`, `correction_norm`.

```text
<zeleno/matrix.hpp>
```

### Quench

Discrete post-quench expansion using the earlier time and relative-time frequency.

```text
Quench(terms: Seq[Transition])
<zeleno/two_time.hpp>
explicit Quench(std::vector<Transition> terms)
```

### Quench.at

Return the complex pole spectrum at fixed nonnegative earlier time t2.

```text
Quench.at(t2: float) -> Spectrum
<zeleno/two_time.hpp>
Spectrum at(double t2) const
```

[Two-site quench](../examples/quench/): `q.at(np.pi / 4)`.

### Quench.retarded

Evaluate the post-quench retarded function at nonnegative times t1,t2 in that order.

```text
Quench.retarded(t1: float, t2: float) -> complex
<zeleno/two_time.hpp>
Complex retarded(double t1, double t2) const
```

[Two-site quench](../examples/quench/): `q.retarded(np.pi / 4, np.pi / 4)`.

### Quench.time_average

Retain only terms with exactly zero earlier-time oscillation frequency.

```text
Quench.time_average() -> Spectrum
<zeleno/two_time.hpp>
Spectrum time_average() const
```

[Two-site quench](../examples/quench/): `q.time_average()`.

### RealFrequencyGF

Scalar retarded samples at omega + i eta with increasing real omega relative to mu. The nonnegative imaginary offset eta has energy units.

`values`, `conventions`, `statistics`, `omega`, `cancellation`, `eta`.

```text
RealFrequencyGF(omega: Seq[float], values: Seq[complex], statistics: Statistics = Statistics.fermion, eta: float = 0.0, conventions: Conventions = Conventions({}))
<zeleno/samples.hpp>
RealFrequencyGF(std::vector<double> omega, std::vector<Complex> values, Statistics statistics = Statistics::fermion, double eta = 0., Conventions conventions = {})
```

### RealFrequencyGF.dyson

Return the dressed propagator on the same mesh with pointwise cancellation factors. Statistics, coordinates and offset or beta must match.

```text
RealFrequencyGF.dyson(sigma: RealFrequencyGF) -> RealFrequencyGF
<zeleno/samples.hpp>
RealFrequencyGF dyson(const RealFrequencyGF &sigma) const
```

[Sampled functions](../examples/sampled/): `bare.dyson(sigma)`.

### RealFrequencyGF.inverse

Return pointwise reciprocals with the same mesh and physical metadata. A zero sample raises ValueError with its index. The reciprocal is taken in frequency space.

```text
RealFrequencyGF.inverse() -> RealFrequencyGF
<zeleno/samples.hpp>
RealFrequencyGF inverse() const
```

[Sampled functions](../examples/sampled/): `bare.inverse()`.

### RealFrequencyGF.self_energy

Extract the self-energy and cancellation factors from the bare propagator and the interacting propagator g on the same frequency mesh.

```text
RealFrequencyGF.self_energy(g: RealFrequencyGF) -> RealFrequencyGF
<zeleno/samples.hpp>
RealFrequencyGF self_energy(const RealFrequencyGF &g) const
```

[Sampled functions](../examples/sampled/): `bare.self_energy(g)`.

### RealFrequencyGF.spectral_density

Return a linear Spectrum of -Im G/pi for a scalar real spectral measure. A finite eta remains in the line shape; this neither deconvolves nor recovers missing tails.

```text
RealFrequencyGF.spectral_density() -> Spectrum
<zeleno/samples.hpp>
Spectrum spectral_density() const
```

[Sampled functions](../examples/sampled/): `g.spectral_density()`.

### Reconstruction

Positive fitted spectrum, iteration count, weighted deviations and moment errors for fixed line positions.

`spectrum`, `iterations`, `chi_square`, `max_pull`, `moment_errors`.

```text
<zeleno/reconstruction.hpp>
```

### RelativeTime

Trace on increasing time lags. The finite extent limits frequency resolution.

`lag`, `values`, `max_lag`, `box_spacing`.

```text
RelativeTime(lag: Seq[float], values: Seq[complex])
<zeleno/wigner.hpp>
RelativeTime(std::vector<double> lag, std::vector<Complex> values)
```

### RelativeTime.transform

Fourier transform the finite lag trace at angular frequency omega with the selected time window.

```text
RelativeTime.transform(omega: float, window: TimeWindow = TimeWindow.rectangular) -> complex
<zeleno/wigner.hpp>
Complex transform(double omega, TimeWindow window = TimeWindow::rectangular) const
```

[Coherent bath](../examples/memory/): `r.wigner_trace(end/2).transform(0.)`.

### RelativeTime.truncated

Return the relative-time trace restricted to the requested cutoff, interpolating the boundary.

```text
RelativeTime.truncated(cutoff: float) -> RelativeTime
<zeleno/wigner.hpp>
RelativeTime truncated(double cutoff) const
```

[Wigner transform after a quench](../examples/wigner/): `trace.truncated(shorter)`.

### ResolutionShift

Change from a reference, largest magnitude, its index and optional paired statistical error.

```text
ResolutionShift(shift: Array, maximum: float, index: tuple, error: Array | None) -> None
```

### SelfEnergyScan

Raw and damping-corrected samples, violation and clipping counts, minimum original damping and its frequency.

`raw`, `corrected`, `violations`, `clipped`, `minimum_damping`, `frequency`.

```text
<zeleno/estimators.hpp>
```

### SlopeFit

Polynomial model of Re Sigma; the damping fit remains linear in frequency squared.

`linear`, `cubic`.

```text
<zeleno/analysis.hpp>
```

### SpectralBounds

Bounds on the central pole, closed window mass, exterior mass and empty half-gap (None if unbounded).

`pole`, `window`, `exterior`, `gap_upper`.

```text
<zeleno/bounds.hpp>
```

### SpectralFit

Nonnegative component weights, iteration count, data chi-square and largest complex residual in error units. The gap bounds the excess half-objective including the ridge in exact arithmetic.

`weights`, `iterations`, `chi_square`, `max_pull`, `gap`.

```text
<zeleno/spectral_fit.hpp>
```

### Spectrum

Spectral representation of a scalar Green's function. The constructor from_bands admits independent meshes, algebraic thresholds and logarithmic singularities. Discrete poles enter the spectral integral with their residues, without broadening. A real argument selects the retarded boundary value.

`bands`, `grid`, `density`, `poles`, `interpolation`.

```text
Spectrum(energy: Seq[float] = [], density: Seq[complex] = [], poles: Seq[Pole] = [], interpolation: Interpolation = Interpolation.linear)
<zeleno/spectrum.hpp>
explicit Spectrum(std::vector<double> x = {}, std::vector<Complex> density = {}, std::vector<Pole> poles = {}, Interpolation interpolation = Interpolation::linear)
Spectrum(std::vector<double> x, const std::vector<double> &density, std::vector<Pole> poles = {}, Interpolation interpolation = Interpolation::linear)
```

### Spectrum evaluation

Evaluate the spectral integral of dA(E)/(z-E) at one or more frequencies. Real arguments select the retarded limit. Evaluation at a pole or divergent threshold raises an exception.

```text
Spectrum instance(z: Seq[complex]) -> Array[complex128]
Spectrum instance(z: complex) -> complex
<zeleno/spectrum.hpp>
Complex operator()(Complex z) const
std::vector<Complex> operator()(std::span<const Complex> z) const
std::vector<Complex> operator()(std::span<const double> omega) const
```

[Hubbard atom](../examples/hubbard-atom/): `s(v)`.

### Spectrum.boson_time

Evaluate the bosonic Green's function from the commutator spectrum and subtract static_weight. A band crossing zero requires a knot of vanishing density there.

```text
Spectrum.boson_time(tau: Seq[float], beta: float, static_weight: complex = 0.0, atol: float = 1e-11) -> Array[complex128]
Spectrum.boson_time(tau: float, beta: float, static_weight: complex = 0.0, atol: float = 1e-11) -> complex
<zeleno/spectrum.hpp>
Complex boson_time(double tau, double beta, Complex static_weight = 0., double atol = 1e-11) const
std::vector<Complex> boson_time(std::span<const double> tau, double beta, Complex static_weight = 0., double atol = 1e-11) const
```

[Bosonic Fourier pair](../examples/oscillator/): `s.boson_time(t, beta)`.

### Spectrum.broadened

Evaluate the spectral density after convolution with a Lorentzian of positive half-width.

```text
Spectrum.broadened(energy: float, width: float) -> complex
<zeleno/spectrum.hpp>
Complex broadened(double energy, double width) const
```

[Power-law singularities and pseudogaps](../examples/power-law/): `dos.broadened(0, x)`.

### Spectrum.compress_poles

Replace groups of positive lines within a specified energy span by their weighted centroids, conserving the zeroth and first moments up to roundoff.

```text
Spectrum.compress_poles(tolerance: float) -> Spectrum
<zeleno/spectrum.hpp>
Spectrum compress_poles(double tolerance) const
```

[From bath levels to a chain](../examples/bath-chain/): `star.compress_poles(d / 2)`.

### Spectrum.continuum

Evaluate the continuous part of the spectral density, including all threshold factors. Evaluation at a divergent edge raises an exception.

```text
Spectrum.continuum(energy: float) -> complex
<zeleno/spectrum.hpp>
Complex continuum(double e) const
```

[Yu–Shiba–Rusinov states](../examples/shiba/): `s.continuum(1.5)`.

### Spectrum.continuum_gaps

Bounded gaps of the continua, ignoring discrete levels.

```text
Spectrum.continuum_gaps() -> list[tuple[float, float]]
<zeleno/spectrum.hpp>
std::vector<Interval> continuum_gaps() const
```

[Subgap end state](../examples/subgap-state/): `local.continuum_gaps()`.

### Spectrum.continuum_support

Merged support of nonzero continuum panels alone.

```text
Spectrum.continuum_support() -> list[tuple[float, float]]
<zeleno/spectrum.hpp>
std::vector<Interval> continuum_support() const
```

[Two-band semiconductor](../examples/hard-gap/): `s.continuum_support()`.

### Spectrum.continuum_weight

Integrate only the continua on [lower, upper).

```text
Spectrum.continuum_weight(lower: float, upper: float) -> complex
<zeleno/spectrum.hpp>
Complex continuum_weight(double a, double b) const
```

[Finite-band resonant level](../examples/bound-level/): `local.continuum_weight(-1, 1)`.

### Spectrum.from_bands

Combine independent continuum bands and discrete poles. Overlapping densities add.

```text
Spectrum.from_bands(bands: Seq[Band], poles: Seq[Pole] = []) -> Spectrum
<zeleno/spectrum.hpp>
static Spectrum from_bands(std::vector<Band> bands, std::vector<Pole> poles = {})
```

[Bethe DMFT step](../examples/bethe-step/): `z.Spectrum.from_bands([band])`.

### Spectrum.from_density

Build a continuum from paired energies and real or complex density samples. No implicit normalization.

```text
Spectrum.from_density(energy: Seq[float], density: Seq[complex], interpolation: Interpolation = Interpolation.linear) -> Spectrum
<zeleno/spectrum.hpp>
static Spectrum from_density(std::vector<double> energy, std::vector<Complex> density, Interpolation interpolation = Interpolation::linear)
static Spectrum from_density(std::vector<double> energy, const std::vector<double> &density, Interpolation interpolation = Interpolation::linear)
```

[Cubic band](../examples/weighted-band/): `Spectrum.from_density(e, a, interpolation=Interpolation.steffen)`.

### Spectrum.from_imaginary_part

Convert real signed Im G^R to density -Im G^R/pi. Requires a scalar real spectral measure; excludes complex off-diagonal weights.

```text
Spectrum.from_imaginary_part(energy: Seq[float], imaginary: Seq[float], interpolation: Interpolation = Interpolation.linear) -> Spectrum
<zeleno/spectrum.hpp>
static Spectrum from_imaginary_part(std::vector<double> energy, std::vector<double> imaginary, Interpolation interpolation = Interpolation::linear)
```

[Asymmetric band](../examples/kramers-kronig/): `Spectrum.from_imaginary_part(energy, imaginary)`.

### Spectrum.from_poles

Build a pure line spectrum from integrated weights without adding a numerical width.

```text
Spectrum.from_poles(poles: Seq[Pole]) -> Spectrum
<zeleno/spectrum.hpp>
static Spectrum from_poles(std::vector<Pole> poles)
```

[Diagrams for a single level](../examples/local-diagrams/): `z.Spectrum.from_poles([z.Pole(e, 1)])`.

### Spectrum.gaps

Bounded open gaps between support components, split at discrete lines.

```text
Spectrum.gaps() -> list[tuple[float, float]]
<zeleno/spectrum.hpp>
std::vector<Interval> gaps() const
```

[Two-band semiconductor](../examples/hard-gap/): `s.gaps()`.

### Spectrum.imaginary_time

Evaluate the fermionic Green's function for 0 <= tau <= beta at inverse temperature beta. Endpoint values are one-sided; atol is the absolute integration tolerance.

```text
Spectrum.imaginary_time(tau: Seq[float], beta: float, atol: float = 1e-11) -> Array[complex128]
Spectrum.imaginary_time(tau: float, beta: float, atol: float = 1e-11) -> complex
<zeleno/spectrum.hpp>
Complex imaginary_time(double tau, double beta, double atol = 1e-11) const
std::vector<Complex> imaginary_time(std::span<const double> tau, double beta, double atol = 1e-11) const
```

[Hubbard atom](../examples/hubbard-atom/): `s.imaginary_time(beta / 2, beta)`.

### Spectrum.integrate

Integrate a finite complex scalar function of energy against poles and bands. Supply extra breakpoints for discontinuities and narrow features. The kernel is evaluated at every nonzero pole.

```text
Spectrum.integrate(kernel: Callable, cuts: Seq[float] = [], atol: float = 1e-11) -> complex
<zeleno/spectrum.hpp>
template<class Kernel> Complex integrate(const Kernel &kernel, std::vector<double> cuts = {}, double atol = 1e-11) const
```

[Gapped bands](../examples/gapped-bands/): `dos.integrate(lambda e: e * e)`.

### Spectrum.merge_poles

Sum the residues of levels within an absolute tolerance of the lowest energy in each group. The combined pole lies at that energy.

```text
Spectrum.merge_poles(tolerance: float = 0.0) -> Spectrum
<zeleno/spectrum.hpp>
Spectrum merge_poles(double tolerance = 0.) const
```

[Yu–Shiba–Rusinov states](../examples/shiba/): `(0.5 * (up + up.reflected())).merge_poles()`.

### Spectrum.moment

Integrate `E**n` over the continuum and discrete poles. The zeroth moment is the total spectral weight.

```text
Spectrum.moment(n: int) -> complex
<zeleno/spectrum.hpp>
Complex moment(unsigned n) const
```

[Bethe DMFT step](../examples/bethe-step/): `dos.moment(0)`.

### Spectrum.moment_about

Integrate `(E-origin)**n` directly against the continuum and discrete lines.

```text
Spectrum.moment_about(n: int, origin: float) -> complex
<zeleno/spectrum.hpp>
Complex moment_about(unsigned n, double origin) const
```

[Gapped bands](../examples/gapped-bands/): `dos.moment_about(2, dos.moment(1).real)`.

### Spectrum.occupation

Integrate the Fermi factor against the full measure at nonnegative temperature. For a canonical diagonal element this is occupation per spin.

```text
Spectrum.occupation(temperature: float, atol: float = 1e-11) -> complex
<zeleno/spectrum.hpp>
Complex occupation(double temperature, double atol = 1e-11) const
```

[Atomic response](../examples/atomic-response/): `energy.occupation(1 / beta)`.

### Spectrum.only_poles

Return the discrete part without broadening.

```text
Spectrum.only_poles() -> Spectrum
<zeleno/spectrum.hpp>
Spectrum only_poles() const
```

[Superconducting heterostructure](../examples/heterostructure/): `s.only_poles()`.

### Spectrum.pole_weight

Sum residues on [lower, upper).

```text
Spectrum.pole_weight(lower: float, upper: float) -> complex
<zeleno/spectrum.hpp>
Complex pole_weight(double a, double b) const
```

[Atomic response](../examples/atomic-response/): `pairs.pole_weight(u / 2, 2 * u)`.

### Spectrum.poles_in

Select lines in [lower, upper) in input order.

```text
Spectrum.poles_in(lower: float, upper: float) -> list[Pole]
<zeleno/spectrum.hpp>
std::vector<Pole> poles_in(double a, double b) const
```

[Subgap end state](../examples/subgap-state/): `local.poles_in(lo, hi)`.

### Spectrum.refine

Linearize each smooth band prefactor adaptively, retaining its active knots and spectral thresholds.

```text
Spectrum.refine(atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> Spectrum
<zeleno/spectrum.hpp>
Spectrum refine(double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) const
```

[Gapped bands](../examples/gapped-bands/): `adaptive.spectrum.refine()`.

### Spectrum.reflected

Reflect all energies through zero, leaving residues unchanged.

```text
Spectrum.reflected() -> Spectrum
<zeleno/spectrum.hpp>
Spectrum reflected() const
```

[Atomic response](../examples/atomic-response/): `occ.reflected()`.

### Spectrum.regrid

Resample prefactors on a covering mesh, adding window ends and original zero knots. Keep isolated lines.

```text
Spectrum.regrid(grid: Seq[float]) -> Spectrum
<zeleno/spectrum.hpp>
Spectrum regrid(std::span<const double> grid) const
```

[Gapped bands](../examples/gapped-bands/): `dos.regrid(grid)`.

### Spectrum.restrict

Restrict the spectrum to [lower, upper) with the original interpolant.

```text
Spectrum.restrict(lower: float, upper: float) -> Spectrum
<zeleno/spectrum.hpp>
Spectrum restrict(double a, double b) const
```

[Body-centered cubic lattice](../examples/bcc-peak/): `(positive + positive.reflected()).restrict(-0.01, 0.01)`.

### Spectrum.reweight

Multiply the measure by a continuous energy-dependent factor. Poles are exact. Adapt the linear prefactor per band, retaining the original edge factors. Supply cuts to resolve narrow features.

```text
Spectrum.reweight(kernel: Callable, cuts: Seq[float] = [], atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> Spectrum
<zeleno/spectrum.hpp>
template<class Kernel> Spectrum reweight(const Kernel &kernel, std::vector<double> cuts = {}, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) const
```

[Atomic response](../examples/atomic-response/): `s.reweight(lambda e: e + u / 2)`.

### Spectrum.shifted

Translate all energies by offset.

```text
Spectrum.shifted(offset: float) -> Spectrum
<zeleno/spectrum.hpp>
Spectrum shifted(double offset) const
```

[Superconducting heterostructure](../examples/heterostructure/): `layer.shifted(gap)`.

### Spectrum.simplify

Reduce the number of linear knots using absolute and relative prefactor errors, retaining gaps.

```text
Spectrum.simplify(atol: float = 1e-08, rtol: float = 1e-05) -> Spectrum
<zeleno/spectrum.hpp>
Spectrum simplify(double atol = 1e-8, double rtol = 1e-5) const
```

[Gapped bands](../examples/gapped-bands/): `dos.regrid(grid).simplify()`.

### Spectrum.support

Merged closed support of nonzero components, including isolated levels.

```text
Spectrum.support() -> list[tuple[float, float]]
<zeleno/spectrum.hpp>
std::vector<Interval> support() const
```

[Two-band semiconductor](../examples/hard-gap/): `t.support()`.

### Spectrum.tail

Evaluate the compact-support moment expansion outside the support radius with an absolute omitted-tail bound.

```text
Spectrum.tail(z: complex, terms: int) -> TailEstimate
<zeleno/spectrum.hpp>
TailEstimate tail(Complex z, unsigned terms) const
```

[Cubic band](../examples/weighted-band/): `s.tail(5j, 8)`.

### Spectrum.thermal_split

Return occupied and empty measures, weighted by f(E) and f(-E). At zero temperature split each zero-energy line equally and restrict bands exactly.

```text
Spectrum.thermal_split(temperature: float, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> tuple[Spectrum, Spectrum]
<zeleno/spectrum.hpp>
std::pair<Spectrum,Spectrum> thermal_split(double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000) const
```

[Atomic response](../examples/atomic-response/): `s.thermal_split(1 / beta)`.

### Spectrum.weight

Integrate the full measure on [lower, upper).

```text
Spectrum.weight(lower: float, upper: float) -> complex
<zeleno/spectrum.hpp>
Complex weight(double a, double b) const
```

[Power-law singularities and pseudogaps](../examples/power-law/): `dos.weight(-x, x)`.

### Spectrum.weighted

Integrate `E**order` dA(E)/(z-E), including explicit pole contributions.

```text
Spectrum.weighted(z: complex, order: int) -> complex
<zeleno/spectrum.hpp>
Complex weighted(Complex z, unsigned order) const
```

[Cubic band](../examples/weighted-band/): `s.weighted(z, 1)`.

### Spectrum.weighted_about

Integrate `(E-origin)**order` dA(E)/(z-E) without subtracting large raw moments.

```text
Spectrum.weighted_about(z: complex, order: int, origin: float) -> complex
<zeleno/spectrum.hpp>
Complex weighted_about(Complex z, unsigned order, double origin) const
```

[Cubic band](../examples/weighted-band/): `s.weighted_about(1j, 1, 0.5)`.

### Spectrum.without_poles

Return the continuum part, retaining the individual meshes.

```text
Spectrum.without_poles() -> Spectrum
<zeleno/spectrum.hpp>
Spectrum without_poles() const
```

[Lieb lattice in imaginary time](../examples/lieb-flat/): `dos.without_poles()`.

### Statistics

Fermionic antiperiodicity or bosonic periodicity in imaginary time.

`fermion`, `boson`.

```text
<zeleno/common.hpp>
```

### Status

Physical comparison outcome. Inconclusive denotes insufficient resolution or information.

`passed`, `failed`, `inconclusive`, `not_applicable`.

```text
<zeleno/diagnostics.hpp>
```

### Suppression

Whether the central density is below threshold and optional crossing energies on either side.

`suppressed`, `left`, `right`.

```text
<zeleno/analysis.hpp>
```

### TailEstimate

Moment expansion value and absolute truncation bound, excluding roundoff and data errors.

`value`, `truncation_bound`.

```text
<zeleno/spectrum.hpp>
```

### TailFit

Complex moments in ascending inverse powers starting at 1/z and RMS residual in units of the samples.

`moments`, `rms_residual`.

```text
<zeleno/matrix.hpp>
```

### TimeWindow

Relative-time weighting before Fourier transformation.

`rectangular`, `hann`.

```text
<zeleno/wigner.hpp>
```

### TransformPlan

Cached Cauchy transform of a fixed Spectrum. Near panels are integrated directly; distant blocks use moments.

```text
TransformPlan(spectrum: Spectrum)
<zeleno/batch.hpp>
explicit TransformPlan(Spectrum spectrum)
```

### TransformPlan evaluation

Evaluate the cached spectral transform at one frequency, using the retarded limit on the real axis.

```text
TransformPlan instance(z: complex) -> complex
<zeleno/batch.hpp>
Complex operator()(Complex z) const
```

[Batched propagators](../examples/batch/): `plan(1j)`.

### TransformPlan.evaluate

Evaluate the complex spectral transform in input order. Positive worker counts partition output frequencies, not the spectral sum.

```text
TransformPlan.evaluate(z: Seq[complex], workers: int = 1) -> Array[complex128]
<zeleno/batch.hpp>
std::vector<Complex> evaluate(std::span<const Complex> z, size_t workers = 1) const
```

[Batched propagators](../examples/batch/): `plan.evaluate(freq)`.

### TransformPlan.evaluate_into

Fill the supplied writable contiguous complex128 output vector, matching the size of the contiguous complex128 input.

```text
TransformPlan.evaluate_into(z: Array[complex128], out: Array[complex128], workers: int = 1) -> None
<zeleno/batch.hpp>
void evaluate_into(std::span<const Complex> z, std::span<Complex> out, size_t workers = 1) const
```

[Batched propagators](../examples/batch/): `plan.evaluate_into(freq, values, workers=2)`.

### Transition

Quench term with pole at energy and residue weight times exp(-i omega t2) at the earlier time t2.

`energy`, `omega`, `weight`.

```text
Transition(energy: float, omega: float, weight: complex)
<zeleno/two_time.hpp>
```

### TwoTime

Retarded triangle. Column j stores samples at (i,j) for i from j through N-1.

`times`.

```text
TwoTime(times: Seq[float], columns: Seq[Seq[complex]])
<zeleno/two_time.hpp>
TwoTime(std::vector<double> times, std::vector<std::vector<Complex>> columns)
```

### TwoTime evaluation

Read the retarded value at zero-based time indices i,j, respecting causality.

```text
TwoTime instance(i: int, j: int) -> complex
<zeleno/two_time.hpp>
Complex operator()(size_t i, size_t j) const
```

[Coherent bath](../examples/memory/): `r(n,0)`.

### TwoTime.transform

Integrate the retarded column starting at index j over positive lags at angular frequency omega.

```text
TwoTime.transform(j: int, omega: float) -> complex
<zeleno/two_time.hpp>
Complex transform(size_t j, double omega) const
```

[Coherent bath](../examples/memory/): `r.transform(0, 0.0)`.

### TwoTime.wigner_trace

Interpolate at fixed center time and return a relative-time trace over the available domain.

```text
TwoTime.wigner_trace(center: float) -> RelativeTime
<zeleno/two_time.hpp>
RelativeTime wigner_trace(double center) const
```

[Coherent bath](../examples/memory/): `r.wigner_trace(end / 2)`.

### ZelenoNumericalWarning

Unusual numerical scales: check input units, mesh precision and resolution.

## Functions

### adaptive_broaden

Average adaptively broadened spectra over twists, retaining the elastic weight separately.

```text
adaptive_broaden(runs: Seq[AdaptiveRun], omega: Seq[float], alpha: float) -> AdaptiveResult
<zeleno/nrg.hpp>
AdaptiveResult adaptive_broaden(std::span<const AdaptiveRun> runs, std::span<const double> omega, double alpha)
```

[Adaptive NRG](../examples/nrg-adaptive/): `z.adaptive_broaden(runs, omega, alpha=1.0)`.

### adaptive_convolve

Apply adaptive broadening followed by linear smoothing, including the elastic line. Positive refinement controls internal sampling.

```text
adaptive_convolve(runs: Seq[AdaptiveRun], omega: Seq[float], alpha: float, sigma: float, kernel: Convolution, refinement: int = 1) -> Array[complex128]
<zeleno/nrg.hpp>
std::vector<Complex> adaptive_convolve(std::span<const AdaptiveRun> runs, std::span<const double> omega, double alpha, double sigma, Convolution kernel, unsigned refinement = 1)
```

[Adaptive NRG](../examples/nrg-adaptive/): `z.adaptive_convolve(runs, omega, 1.0, 0.03, z.Convolution.fermi_derivative)`.

### attainable_digits

Estimate decimal digits retained after cancellation for a common relative input error, at least binary64 epsilon. Zero means no relative precision is predicted. This is a sensitivity estimate, not an error bound.

```text
attainable_digits(cancellation: float, relative_error: float = 2.220446049250313e-16) -> float
<zeleno/diagnostics.hpp>
double attainable_digits(double cancellation, double relative_error = std::numeric_limits<double>::epsilon())
```

[Dyson cancellation](../examples/dyson-grid/): `z.attainable_digits(c)`.

### audit_impurity

Check a spin-symmetric Anderson impurity with full Sigma, level relative to mu, per-spin occupation and optional measured double occupancy. Supply three GF objects or matched MatsubaraGF or RealFrequencyGF tables. Infinite beta is supported only for retarded tables. Optional other_spin and estimator refer to G and Sigma respectively. List imposed finding names to mark dependent checks. Finite-cutoff thermal comparisons report the half-cutoff drift.

```text
audit_impurity(G: GF, Sigma: GF, Delta: GF, U: float, epsilon_d: float, beta: float, occupation: float, double_occupancy: float | None = None, atol: float = 1e-08, particle_hole: bool = False, other_spin: GF | None = None, estimator: GF | None = None, imposed: Seq[str] = [], count: int = 256) -> list[Finding]
audit_impurity(G: MatsubaraGF, Sigma: MatsubaraGF, Delta: MatsubaraGF, U: float, epsilon_d: float, beta: float, occupation: float, double_occupancy: float | None = None, atol: float = 1e-08, particle_hole: bool = False, other_spin: MatsubaraGF | None = None, estimator: MatsubaraGF | None = None, imposed: Seq[str] = []) -> list[Finding]
audit_impurity(G: RealFrequencyGF, Sigma: RealFrequencyGF, Delta: RealFrequencyGF, U: float, epsilon_d: float, beta: float, occupation: float, double_occupancy: float | None = None, atol: float = 1e-08, particle_hole: bool = False, other_spin: RealFrequencyGF | None = None, estimator: RealFrequencyGF | None = None, imposed: Seq[str] = [], wide_band: bool = False, fermi_liquid: bool = False) -> list[Finding]
<zeleno/impurity.hpp>
Report audit_impurity(const GF &g, const GF &sigma, const GF &delta, const ImpurityParameters &p, int count = 256, const GF *other_spin = nullptr, const GF *estimator = nullptr)
Report audit_impurity(const MatsubaraGF &g, const MatsubaraGF &sigma, const MatsubaraGF &delta, const ImpurityParameters &p, const MatsubaraGF *other_spin = nullptr, const MatsubaraGF *estimator = nullptr)
Report audit_impurity(const RealFrequencyGF &g, const RealFrequencyGF &sigma, const RealFrequencyGF &delta, const ImpurityParameters &p, bool wide_band = false, bool fermi_liquid = false, const RealFrequencyGF *other_spin = nullptr, const RealFrequencyGF *estimator = nullptr)
```

[Atomic response](../examples/atomic-response/): `z.audit_impurity(g, sigma, z.GF(0.0), u, -u / 2, beta, 0.5, expected, particle_hole=True, imposed=['Half filling'])`.

### bath_pole

Find the inverse residue at a zero in a specified open spectral gap. Return None if absent; weight inside the gap is invalid.

```text
bath_pole(spectrum: Spectrum, lower: float, upper: float, normalization_tolerance: float = 1e-10) -> Pole | None
<zeleno/bath.hpp>
std::optional<Pole> bath_pole(const Spectrum &spectrum, double lower, double upper, double normalization_tolerance = 1e-10)
```

[Gapped bands](../examples/gapped-bands/): `z.bath_pole(dos, -0.5, 0.5)`.

### bath_poles

Locate inverse-propagator residues in the gaps of a normalized scalar spectral measure.

```text
bath_poles(spectrum: Spectrum, normalization_tolerance: float = 1e-10) -> list[Pole]
<zeleno/bath.hpp>
std::vector<Pole> bath_poles(const Spectrum &spectrum, double normalization_tolerance = 1e-10)
```

[Gapped bands](../examples/gapped-bands/): `z.bath_poles(dos)`.

### bin_poles

Distribute each pole between adjacent mesh points while preserving its weight and first moment. The result is a discrete spectrum.

```text
bin_poles(poles: Seq[Pole], grid: Seq[float]) -> list[Pole]
<zeleno/uncertainty.hpp>
std::vector<Pole> bin_poles(std::span<const Pole> poles, std::span<const double> grid)
```

[Spectral resolution](../examples/resolution/): `z.bin_poles(lines, x)`.

### bound_states

Find poles of the local Dyson propagator in an open continuum gap. Include static terms in level; hybridization and self_energy are nonnegative dynamic spectral measures.

```text
bound_states(level: float, hybridization: Spectrum, lower: float, upper: float, self_energy: Spectrum = Spectrum()) -> list[Pole]
<zeleno/bath.hpp>
std::vector<Pole> bound_states(double level, const Spectrum &hybridization, double lower, double upper, const Spectrum &self_energy = Spectrum())
```

[Two-band semiconductor](../examples/hard-gap/): `z.bound_states(0, v * v * t, lo, hi)`.

### broaden

Sum normalized line shapes at the specified frequencies. The Gaussian width is sqrt(2) times the standard deviation; the Lorentzian width is the half-width at half maximum. Logarithmic broadening has a dimensionless width and requires nonzero transition energies.

```text
broaden(poles: Seq[Pole], omega: Seq[float], width: float, kernel: Kernel = Kernel.gaussian) -> Array[complex128]
<zeleno/broaden.hpp>
std::vector<Complex> broaden(std::span<const Pole> poles, std::span<const double> omega, double width, Kernel kernel = Kernel::gaussian)
```

[Three broadening kernels](../examples/broaden-lines/): `z.broaden(poles, w, width, k)`.

### bubble

Return the negative fermionic sum of a(iw)b(iw+i nu), per spin, with integer bosonic transfer index and tail corrections. Converge count well beyond the transfer and energy scales.

```text
bubble(a: GF, b: GF, beta: float, transfer: int = 0, count: int = 128, moments: int = 8) -> complex
<zeleno/sums.hpp>
Complex bubble(const GF &a, const GF &b, double beta, int transfer = 0, int count = 128, unsigned moments = 8)
```

[Atomic response](../examples/atomic-response/): `z.bubble(g, g, beta)`.

### central_peak

Find the connected interval about zero where the linear interpolant of a nonnegative density is at least fraction times its positive value at zero. Use 0 < fraction < 1. Unbracketed sides are None. The center need not be the global maximum.

```text
central_peak(energy: Seq[float], density: Seq[float], fraction: float = 0.5) -> PeakInterval
<zeleno/analysis.hpp>
PeakInterval central_peak(std::span<const double> x, std::span<const double> a, double fraction = .5)
PeakInterval central_peak(std::span<const double> x, std::span<const Complex> a, double fraction = .5)
```

[Resonant level](../examples/resonant-level/): `z.central_peak(w - e, a)`.

### chain

Evaluate the normalized 1D nearest-neighbor resolvent with band edges at +/-D. Exact edges are singular.

```text
chain(z: complex, D: float = 1.0) -> complex
<zeleno/hilbert.hpp>
Complex chain(Complex z, double D = 1)
```

[Chain, square and Lieb DOS](../examples/lattice-dos/): `z.chain(w)`.

### check_causality

Minimum Pick eigenvalue for upper-half-plane samples. Optional absolute errors are norm bounds per sample. Inconclusive means that perturbations can affect the decision.

```text
check_causality(points: Seq[complex], values: Seq[complex], errors: Seq[float] = [], atol: float = 0.0) -> Finding
<zeleno/causality.hpp>
Finding check_causality(std::span<const Complex> points, std::span<const Complex> values, std::span<const double> errors = {}, double atol = 0.)
```

[Pick and moment tests](../examples/causal-samples/): `z.check_causality(points, values, [error, error])`.

### check_friedel

Compare -Gamma Im G^R(0) with sin(pi n)^2 per spin. Requires a regular zero-temperature Fermi liquid with positive damping in the wide-band limit and zero display broadening.

```text
check_friedel(g_zero: complex, gamma: float, occupation: float, temperature: float, wide_band: bool, fermi_liquid: bool, atol: float = 1e-08) -> Finding
<zeleno/impurity.hpp>
Finding check_friedel(Complex g_zero, double gamma, double occupation, double temperature, bool wide_band, bool fermi_liquid, double atol = 1e-8)
```

[Resonant level](../examples/resonant-level/): `z.check_friedel(g[w == 0][0], gamma, n, 0.0, wide_band=True, fermi_liquid=True)`.

### check_joint

Test one positive measure against upper-half-plane values and moments from M0. Remove static terms first. Absolute norm bounds apply separately to samples and moments. A pass is necessary, not sufficient; scale energies before forming high orders.

```text
check_joint(points: Seq[complex], values: Seq[complex], moments: Seq[complex], support: tuple[float, float] | None = None, errors: Seq[float] = [], moment_errors: Seq[float] = [], atol: float = 0.0) -> list[Finding]
<zeleno/causality.hpp>
Report check_joint(std::span<const Complex> points, std::span<const Complex> values, std::span<const Complex> moments, std::optional<Interval> support = {}, std::span<const double> errors = {}, std::span<const double> moment_errors = {}, double atol = 0.)
```

[Pick and moment tests](../examples/causal-samples/): `z.check_joint(points, values, moments, errors=[error, error])`.

### check_moments

Check Hermiticity and Hankel positivity from M0 onward. A finite support interval adds localizing matrices. Use consistent energy scaling for the moments and the interval.

```text
check_moments(moments: Seq[complex], support: tuple[float, float] | None = None, errors: Seq[float] = [], atol: float = 0.0) -> list[Finding]
<zeleno/causality.hpp>
Report check_moments(std::span<const Complex> moments, std::optional<Interval> support = {}, std::span<const double> errors = {}, double atol = 0.)
```

[Pick and moment tests](../examples/causal-samples/): `z.check_moments(moments, (-1, 1))`.

### check_samples

Compare real and complex samples to one supplied GF. Test the absolute or Frobenius residual at each point against atol plus its absolute measurement error.

```text
check_samples(g: GF, points: Seq[complex], values: Seq[complex], errors: Seq[float] = [], atol: float = 1e-10) -> list[Finding]
<zeleno/causality.hpp>
Report check_samples(const GF &g, std::span<const Complex> points, std::span<const Complex> values, std::span<const double> errors = {}, double atol = 1e-10)
```

[Pick and moment tests](../examples/causal-samples/): `z.check_samples(z.GF(s), [0, *points], [0, *values])`.

### check_stieltjes

Check scalar samples at fixed real part and increasing positive eta. Report the spectral sign, then consecutive divided differences of -Im G / eta and -eta Im G in eta squared through max_order (0 to 64) or the last available order. Each finding gives a signed margin in sample units and the starting eta of the worst window. Errors are absolute bounds per sample.

```text
check_stieltjes(eta: Seq[float], values: Seq[complex], max_order: int = 4, errors: Seq[float] = [], atol: float = 0.0) -> list[Finding]
<zeleno/causality.hpp>
Report check_stieltjes(std::span<const double> eta, std::span<const Complex> values, size_t max_order = 4, std::span<const double> errors = {}, double atol = 0.)
```

[Pick and moment tests](../examples/causal-samples/): `z.check_stieltjes([1, 3], values, 1, [error, error])`.

### compare_self_energy

Compare ratio and symmetric estimators from aligned propagator and composite samples. Report the largest disagreement before damping correction.

```text
compare_self_energy(omega: Seq[float], hartree: float, g: Seq[complex], left: Seq[complex], right: Seq[complex], composite: Seq[complex], floor: float = 0.0) -> EstimatorComparison
<zeleno/estimators.hpp>
EstimatorComparison compare_self_energy(std::span<const double> omega, double hartree, std::span<const Complex> g, std::span<const Complex> left, std::span<const Complex> right, std::span<const Complex> composite, double floor = 0.)
```

[Self-energy estimators](../examples/estimator-comparison/): `z.compare_self_energy(w, 1.0, g, f, f, 2 * f, floor=0.01)`.

### completed_boson_time

Return the Bose thermal integral including integrable exterior density tails and a separate static correlation.

```text
completed_boson_time(spectrum: Spectrum, tau: float, beta: float, coefficients: Seq[complex], static_weight: complex = 0.0, atol: float = 1e-11) -> complex
<zeleno/completion.hpp>
Complex completed_boson_time(const Spectrum &s, double tau, double beta, std::span<const Complex> coefficients, Complex static_weight = 0., double atol = 1e-11)
```

[Matrix completion](../examples/matrix-thermal/): `z.completed_boson_time(boson.element(0, 1), beta / 2, beta, [0.0, 0.0, 0.0, p[0, 1]])`.

### completed_imaginary_time

Return fermionic G(tau) including integrable inverse-power density tails on both sides of the measured band.

```text
completed_imaginary_time(spectrum: Spectrum, tau: float, beta: float, coefficients: Seq[complex], atol: float = 1e-11) -> complex
<zeleno/completion.hpp>
Complex completed_imaginary_time(const Spectrum &s, double tau, double beta, std::span<const Complex> coefficients, double atol = 1e-11)
```

[Inverse-square tails](../examples/spectral-tail/): `z.completed_imaginary_time(s, 4.0, 4.0, c)`.

### completed_occupation

Include both exterior tails in the Fermi integral. The exterior density must have finite absolute mass.

```text
completed_occupation(spectrum: Spectrum, temperature: float, coefficients: Seq[complex], atol: float = 1e-11) -> complex
<zeleno/completion.hpp>
Complex completed_occupation(const Spectrum &s, double temperature, std::span<const Complex> coefficients, double atol = 1e-11)
```

[Inverse-square tails](../examples/spectral-tail/): `z.completed_occupation(s, 0.25, c)`.

### completed_transform

Add signed inverse-energy density tails and a static constant to the Cauchy transform. Coefficient index k multiplies `E**(-k)`, starting at the constant density k=0.

```text
completed_transform(spectrum: Spectrum, z: complex, coefficients: Seq[complex], constant: complex = 0.0) -> CompletedTransform
<zeleno/completion.hpp>
CompletedTransform<Complex> completed_transform(const Spectrum &s, Complex z, std::span<const Complex> coefficients, Complex constant = 0.)
```

[Inverse-square tails](../examples/spectral-tail/): `z.completed_transform(s, q, [0.0, 0.0, 0.25])`.

### compress

Adaptively replace a positive measure by centroids until every off-axis resolvent and optional positive-temperature occupation bound is at most atol. Retain all input lines by default.

```text
compress(spectrum: Spectrum, mesh: Seq[complex], atol: float, temperature: float | None = None, max_poles: int = 100000, preserve_poles: bool = True) -> Compression
<zeleno/compression.hpp>
Compression compress(const Spectrum &s, std::span<const Complex> mesh, double atol, std::optional<double> temperature = {}, size_t max_poles = 100000, bool preserve_poles = true)
```

[Controlled bath compression](../examples/controlled-bath/): `z.compress(s, [1j], tol, temperature=0.5)`.

### contour_dyson

Solve G = bare + bare * sigma * G for regular scalar contour kernels. Branch layouts and statistics must match.

```text
contour_dyson(bare: Contour, sigma: Contour) -> Contour
<zeleno/contour.hpp>
Contour contour_dyson(const Contour &bare, const Contour &sigma)
```

[Hubbard interaction quench](../examples/contour/): `z.contour_dyson(g, sigma)`.

### convolve

Convolve two scalar measures by adding energies and multiplying weights, without conjugation. Lines and translated bands are explicit. Adaptively interpolate the continuum pairs, optionally seeding additional grid points.

```text
convolve(a: Spectrum, b: Spectrum, grid: Seq[float] = [], atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> Spectrum
<zeleno/convolution.hpp>
Spectrum convolve(const Spectrum &a, const Spectrum &b, std::span<const double> grid = {}, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Atomic response](../examples/atomic-response/): `z.convolve(occ.reflected(), empty)`.

### damping

Return (f.adjoint() - f)/(2i) for a square retarded matrix. Elementwise negative imaginary parts are insufficient.

```text
damping(f: Matrix) -> Matrix
<zeleno/matrix.hpp>
Matrix damping(const Matrix &f)
```

[Coupled orbitals](../examples/matrix-orbitals/): `z.damping(g)`.

### diagnose_cancellation

Locate the largest cancellation factor and estimate decimal digits for binary64 inputs. A zero result or a factor above the dimensionless limit is inconclusive.

```text
diagnose_cancellation(omega: Seq[float], results: DysonSeries, max_cancellation: float) -> list[Finding]
diagnose_cancellation(omega: Seq[float], results: Seq[DysonResult], max_cancellation: float) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_cancellation(std::span<const double> omega, std::span<const DysonResult> results, double max_cancellation)
Report diagnose_cancellation(std::span<const double> omega, const DysonSeries &series, double max_cancellation)
```

[Dyson cancellation](../examples/dyson-grid/): `z.diagnose_cancellation(w, sigma, 100000000.0)`.

### diagnose_conditioning

Check reciprocal condition, relative residual and cancellation across frequencies. Estimate decimal digits for conditioning and cancellation separately. Forward Dyson results default to a formation cancellation limit of `2**26`.

```text
diagnose_conditioning(omega: Seq[float], results: Seq[MatrixDysonResult], min_rcond: float, max_residual: float, max_cancellation: float = 67108864.0) -> list[Finding]
diagnose_conditioning(omega: Seq[float], results: Seq[MatrixEstimate], min_rcond: float, max_residual: float, max_cancellation: float) -> list[Finding]
<zeleno/matrix.hpp>
Report diagnose_conditioning(std::span<const double> omega, std::span<const MatrixDysonResult> results, double min_rcond, double max_residual, double max_cancellation = detail::cancellation_limit)
Report diagnose_conditioning(std::span<const double> omega, std::span<const MatrixEstimate> results, double min_rcond, double max_residual, double max_cancellation)
```

[Two-orbital dimer](../examples/matrix-bath/): `z.diagnose_conditioning(omega, direct, 1e-08, 1e-13, 1000000.0)`.

### diagnose_equal_time

Test the canonical jump, occupation bounds and optional measured occupation at mesh index i.

```text
diagnose_equal_time(data: Keldysh, i: int, atol: float = 1e-08, measured_occupation: float | None = None) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_equal_time(const Keldysh &data, size_t i, double atol = 1e-8, std::optional<double> measured_occupation = {})
```

[Wigner transform after a quench](../examples/wigner/): `z.diagnose_equal_time(data, i, measured_occupation=np.cos(center) ** 2)`.

### diagnose_fdt

Test equilibrium lesser and greater samples against retarded data at the same frequencies relative to mu and the stated temperature.

```text
diagnose_fdt(omega: Seq[float], retarded: Seq[complex], lesser: Seq[complex], greater: Seq[complex], temperature: float, statistics: Statistics = Statistics.fermion, atol: float = 1e-08) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_fdt(std::span<const double> omega, std::span<const Complex> retarded, std::span<const Complex> lesser, std::span<const Complex> greater, double temperature, Statistics statistics = Statistics::fermion, double atol = 1e-8)
```

[Fluctuation–dissipation test](../examples/fluctuation/): `z.diagnose_fdt(w, g, lesser, greater, t)`.

### diagnose_fermion

Test unit mass and nonnegative real weights of a canonical diagonal spectrum. Optional occupation comparison requires temperature.

```text
diagnose_fermion(spectrum: Spectrum, atol: float = 1e-08, first_moment: float | None = None, temperature: float | None = None, measured_occupation: float | None = None) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_fermion(const Spectrum &s, double atol = 1e-8, std::optional<double> first_moment = {}, std::optional<double> temperature = {}, std::optional<double> measured_occupation = {})
```

[Spectral sum rules](../examples/read-spectrum/): `z.diagnose_fermion(s, first_moment=1 / 3)`.

### diagnose_jump

Compare the one-sided endpoints with the supplied anticommutator or commutator using absolute tolerance atol.

```text
diagnose_jump(zero_plus: complex, beta_minus: complex, expected: complex, statistics: Statistics = Statistics.fermion, atol: float = 1e-08) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_jump(Complex zero_plus, Complex beta_minus, Complex expected, Statistics statistics = Statistics::fermion, double atol = 1e-8)
```

[Density to imaginary time](../examples/density-tau/): `z.diagnose_jump(g[0], g[-1], 1.0)`.

### diagnose_low_energy

Compare inner and outer residues and test zero-frequency damping against both window drift and the energy resolution.

```text
diagnose_low_energy(omega: Seq[float], sigma: Seq[complex], inner: float, outer: float, z_tolerance: float, resolution: float, fit: SlopeFit = SlopeFit.linear) -> list[Finding]
<zeleno/analysis.hpp>
Report diagnose_low_energy(std::span<const double> omega, std::span<const Complex> sigma, double inner, double outer, double z_tolerance, double resolution, SlopeFit fit = SlopeFit::linear)
```

[Fit-window dependence](../examples/measured-sigma/): `z.diagnose_low_energy(w, sigma, 0.0625, 0.25, 0.005, 0.0015)`.

### diagnose_memory

Compare a shorter-memory solution with the reference at absolute tolerance atol on the common mesh.

```text
diagnose_memory(reference: Contour, shorter: Contour, atol: float) -> list[Finding]
<zeleno/contour.hpp>
Report diagnose_memory(const Contour &reference, const Contour &shorter, double atol)
```

[Coherent bath](../examples/memory/): `z.diagnose_memory(full, short, atol=0.01)`.

### diagnose_quench

Check the equal-time sum rule at earlier time t2. Equilibrium positivity does not apply to a transient spectrum.

```text
diagnose_quench(quench: Quench, t2: float, atol: float = 1e-08) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_quench(const Quench &q, double t2, double atol = 1e-8)
```

[Two-site quench](../examples/quench/): `diagnose_quench(q, np.pi / 4)`.

### diagnose_thermal_mesh

Compare local frequency steps in the selected energy window with the thermal kernel scale sigma.

```text
diagnose_thermal_mesh(omega: Seq[float], sigma: float, half_width: float, max_step_ratio: float = 1.0) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_thermal_mesh(std::span<const double> omega, double sigma, double half_width, double max_step_ratio = 1.)
```

[Triangular density](../examples/thermal-mesh/): `z.diagnose_thermal_mesh(w, width, half_width=1.0)`.

### diagnose_window

Compare Fourier results against a shorter available lag and optionally test the frequency spacing.

```text
diagnose_window(trace: RelativeTime, omega: Seq[float], shorter: float, atol: float, window: TimeWindow = TimeWindow.rectangular, target_spacing: float | None = None) -> list[Finding]
<zeleno/diagnostics.hpp>
Report diagnose_window(const RelativeTime &trace, std::span<const double> omega, double shorter, double atol, TimeWindow window = TimeWindow::rectangular, std::optional<double> target_spacing = {})
```

[Wigner transform after a quench](../examples/wigner/): `z.diagnose_window(trace, [w], shorter, atol=0.01)`.

### discretize

Discretize a positive continuum at its centroids in each bin and connected band. Retain the original poles. The bins must cover the continuum.

```text
discretize(spectrum: Spectrum, edges: Seq[float]) -> Spectrum
<zeleno/discretization.hpp>
Spectrum discretize(const Spectrum &s, std::span<const double> edges)
```

[From bath levels to a chain](../examples/bath-chain/): `z.discretize(bath, edges)`.

### dyson

Compute G = 1/(1/g0 - sigma) and cancellation factors pointwise. Supply two scalars or matching nonempty vectors. A singular inversion raises an exception.

```text
dyson(g0: Seq[complex], sigma: Seq[complex]) -> DysonSeries
dyson(g0: complex, sigma: complex) -> DysonResult
<zeleno/dyson.hpp>
DysonResult dyson(Complex g0, Complex sigma)
DysonSeries dyson(std::span<const Complex> g0, std::span<const Complex> sigma)
```

[Bethe DMFT step](../examples/bethe-step/): `z.dyson(weiss, sigma)`.

### embedded_zeros

Classify scalar zeros at soft density knots and band edges. Weight refers to -1/G, or to 1/(z-level-Delta) if a level is supplied. Open gaps are excluded.

```text
embedded_zeros(spectrum: Spectrum, level: float | None = None) -> list[InverseZero]
<zeleno/zeros.hpp>
std::vector<InverseZero> embedded_zeros(const Spectrum &s, std::optional<double> level = {})
```

[Inverse of a pseudogap](../examples/soft-zero/): `z.embedded_zeros(s)`.

### fermi

Return the Fermi factor at energy relative to mu. Temperature is nonnegative; at T=0 the value at zero is one half.

```text
fermi(energy: float, temperature: float) -> float
<zeleno/common.hpp>
double fermi(double energy, double temperature)
```

[Orbital Lehmann representation](../examples/matrix-lehmann/): `z.fermi(e, 1 / beta)`.

### fermion_boson

Fermion and boson commutator measures at E+F with weight 1+nB(F)-f(E). A static bosonic correlation contributes static_weight times the fermion spectrum.

```text
fermion_boson(a: Spectrum, b: Spectrum, temperature: float, static_weight: complex = 0.0, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> Spectrum
<zeleno/diagrams.hpp>
Spectrum fermion_boson(const Spectrum &a, const Spectrum &b, double temperature, Complex static_weight = 0., double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Diagrams for a single level](../examples/local-diagrams/): `z.fermion_boson(a, b, t)`.

### fit_spectral_weights

Fit complex observations with real nonnegative weights summing to mass. Each basis row gives all responses of one unit-mass component. Errors weight the complex residuals; ridge multiplies the weights before squaring. The directional stopping tolerance is in weighted residual units.

```text
fit_spectral_weights(basis: Seq[Seq[complex]], values: Seq[complex], mass: float = 1.0, errors: Seq[float] = [], ridge: float = 0.0, atol: float = 1e-10, limit: int = 1000) -> SpectralFit
<zeleno/spectral_fit.hpp>
SpectralFit fit_spectral_weights(std::span<const std::vector<Complex>> basis, std::span<const Complex> values, double mass = 1., std::span<const double> errors = {}, double ridge = 0., double atol = 1e-10, size_t limit = 1000)
```

[Fit to frequency samples](../examples/spectral-fit/): `z.fit_spectral_weights(basis, g, errors=sd)`.

### fit_tail

Fit count inverse powers of complex frequency after removing the known constant. Return moments starting at 1/z and the RMS residual.

```text
fit_tail(z: Seq[complex], values: Seq[complex], count: int, constant: complex = 0.0) -> TailFit
<zeleno/matrix.hpp>
TailFit fit_tail(std::span<const Complex> z, std::span<const Complex> values, unsigned count, Complex constant = 0)
```

[Auxiliary level](../examples/matrix-dyson/): `z.fit_tail(1j * omega, off, count=1)`.

### format_report

Format the numerical findings as a Markdown table.

```text
format_report(report) -> str
```

[Dyson cancellation](../examples/dyson-grid/): `z.format_report(z.diagnose_cancellation(w, sigma, 100000000.0))`.

### fourier

Integrate the linear time interpolant against exp(i omega (time-origin)) over the supplied interval.

```text
fourier(time: Seq[float], values: Seq[complex], omega: float, origin: float = 0.0) -> complex
<zeleno/fourier.hpp>
Complex fourier(std::span<const double> t, std::span<const Complex> values, double omega, double origin = 0)
```

[Coherent bath](../examples/memory/): `z.fourier(t, column, 0.0)`.

### gauss_quadrature

Construct the positive count-node Gaussian rule from the Jacobi chain. The continuum inner product is numerical. Individual quadrature nodes need not be physical levels.

```text
gauss_quadrature(spectrum: Spectrum, count: int) -> Spectrum
<zeleno/discretization.hpp>
Spectrum gauss_quadrature(const Spectrum &s, size_t count)
```

[From bath levels to a chain](../examples/bath-chain/): `z.gauss_quadrature(bath, 2)`.

### gf_distance

Return the largest absolute complex discrepancy on a nonempty frequency mesh.

```text
gf_distance(a: GF, b: GF, mesh: Seq[complex]) -> float
<zeleno/distance.hpp>
double gf_distance(const GF &a, const GF &b, std::span<const Complex> mesh)
```

[Gapped bands](../examples/gapped-bands/): `z.gf_distance(delta, adaptive, [0.5j, 1j])`.

### hilbert

Integrate `E**order` times the interpolated density divided by z-E. Real z selects the upper boundary, not just its principal value.

```text
hilbert(energy: Seq[float], density: Seq[complex], z: complex, interpolation: Interpolation = Interpolation.linear, order: int = 0) -> complex
<zeleno/hilbert.hpp>
Complex hilbert(std::span<const double> x, std::span<const Complex> density, Complex z, Interpolation interpolation = Interpolation::linear, unsigned order = 0)
Complex hilbert(std::span<const double> x, std::span<const double> density, Complex z, Interpolation interpolation = Interpolation::linear, unsigned order = 0)
```

[Three band shapes](../examples/band-shapes/): `z.hilbert([-1.0, 1.0], [0.5, 0.5], 1j * w)`.

### hybridization

Compute Delta = zeta - 1/g with its cancellation factor. Near cancellation form the compensated residual zeta g - 1 before dividing by g. Include the local self-energy subtraction in zeta.

```text
hybridization(zeta: complex, g: complex) -> DysonResult
<zeleno/dyson.hpp>
DysonResult hybridization(Complex zeta, Complex g)
```

[Bethe DMFT step](../examples/bethe-step/): `z.hybridization(q, g)`.

### improved_self_energy

Return hartree + composite - left*right/g. Supply the full composite correlator before subtraction and a nonzero g.

```text
improved_self_energy(hartree: complex, g: complex, left: complex, right: complex, composite: complex) -> complex
improved_self_energy(hartree: complex, g: complex, left: complex, right: complex, *, irreducible: complex) -> complex
<zeleno/dyson.hpp>
Complex improved_self_energy(Complex hartree, Complex g, Complex left, Complex right, Complex composite)
```

[Self-energy estimators](../examples/estimator-comparison/): `z.improved_self_energy(1.0, g[2], f[2], f[2], 2 * f[2])`.

### iw_to_tau

Invert a full ordered Matsubara series with analytic m0/z and `m1/z**2` tails. Even fermion or odd boson length is required. Validate solver coordinates with matsubara_values first.

```text
iw_to_tau(values: Seq[complex], beta: float, tau: Seq[float], m0: complex = 0.0, m1: complex = 0.0, statistics: Statistics = Statistics.fermion) -> Array[complex128]
iw_to_tau(values: Seq[complex], beta: float, tau: float, m0: complex = 0.0, m1: complex = 0.0, statistics: Statistics = Statistics.fermion) -> complex
<zeleno/fourier.hpp>
Complex iw_to_tau(std::span<const Complex> values, double beta, double tau, Complex m0 = 0, Complex m1 = 0, Statistics statistics = Statistics::fermion)
std::vector<Complex> iw_to_tau(std::span<const Complex> values, double beta, std::span<const double> tau, Complex m0 = 0, Complex m1 = 0, Statistics statistics = Statistics::fermion)
```

[Hubbard atom](../examples/hubbard-atom/): `iw_to_tau(g, beta, 0, m0=1)`.

### iw_to_tau_moments

Invert the full ordered mesh at times in [0,beta], restoring higher inverse-frequency powers on omitted pairs to absolute tolerance atol.

```text
iw_to_tau_moments(values: Seq[complex], beta: float, tau: Seq[float], moments: Seq[complex], statistics: Statistics = Statistics.fermion, atol: float = 1e-12) -> Array[complex128]
iw_to_tau_moments(values: Seq[complex], beta: float, tau: float, moments: Seq[complex], statistics: Statistics = Statistics.fermion, atol: float = 1e-12) -> complex
<zeleno/thermal.hpp>
Complex iw_to_tau_moments(std::span<const Complex> values, double beta, double tau, std::span<const Complex> moments, Statistics statistics = Statistics::fermion, double atol = 1e-12)
std::vector<Complex> iw_to_tau_moments(std::span<const Complex> values, double beta, std::span<const double> tau, std::span<const Complex> moments, Statistics statistics = Statistics::fermion, double atol = 1e-12)
```

[Bosonic Fourier pair](../examples/oscillator/): `z.iw_to_tau_moments(g, beta, t, [0, 2 * e, 0, 2 * e ** 3], b)`.

### jackknife

Apply estimator to paired bin means, deleting one whole bin at a time.

```text
jackknife(estimator, *bins) -> Jackknife
<zeleno/uncertainty.hpp>
template<class Estimator> Jackknife jackknife(Estimator estimator, std::span<const std::vector<Complex>> bins)
```

[Paired bins](../examples/jackknife/): `jackknife(lambda x: x, g)`.

### jackknife_bath_pole

Track [energy, residue] in one fixed gap of each spectrum built from paired bin means.

```text
jackknife_bath_pole(make_spectrum, lower, upper, *bins, normalization_tolerance=1e-10) -> Jackknife
```

[Bath pole from paired bins](../examples/bath-pole/): `z.jackknife_bath_pole(dimer, -0.5, 0.5, weight, center)`.

### jackknife_mean

Keep the full and delete-one means for subsequent paired propagation.

```text
jackknife_mean(bins) -> Jackknife
```

[Threshold scan](../examples/gap-test/): `z.jackknife_mean(bins)`.

### kramers_kronig

Reconstruct Re F from the signed imaginary part on an increasing mesh and the real constant at infinity. A nonzero imaginary part at a sharp cutoff gives a logarithmic divergence there.

```text
kramers_kronig(energy: Seq[float], imaginary: Seq[float], omega: Seq[float], constant: float = 0.0, interpolation: Interpolation = Interpolation.linear, endpoint: KKEndpoint = KKEndpoint.physical) -> Array[float64]
<zeleno/hilbert.hpp>
std::vector<double> kramers_kronig(std::span<const double> x, std::span<const double> imaginary, std::span<const double> omega, double constant = 0, Interpolation interpolation = Interpolation::linear, KKEndpoint endpoint = KKEndpoint::physical)
```

[Finite-window dispersion](../examples/kk-grid/): `z.kramers_kronig(x, y, w)`.

### langreth

Convolve scalar contour kernels on identical meshes and branches, including the imaginary integration measure -i d tau.

```text
langreth(a: Contour, b: Contour) -> Contour
<zeleno/contour.hpp>
Contour langreth(const Contour &a, const Contour &b)
```

[Coherent bath](../examples/memory/): `z.langreth(g, sigma)`.

### lattice_hybridization

Extract the centered lattice bath from a real DOS at shifted frequency z. Reject mass outside normalization_tolerance; report cancellation.

```text
lattice_hybridization(dos: Spectrum, z: complex, normalization_tolerance: float = 1e-10) -> DysonResult
<zeleno/dyson.hpp>
DysonResult lattice_hybridization(const Spectrum &dos, Complex z, double normalization_tolerance = 1e-10)
```

[Bethe DMFT step](../examples/bethe-step/): `z.lattice_hybridization(dos, q, 0.0003)`.

### lehmann

Use eigenenergies of H-mu N and square operator tables in the same eigenbasis. The second amplitude is conjugated and defaults to the first. Infinite beta gives equal weights within the ground space. Exactly degenerate bosonic transitions contribute to static_weight.

```text
lehmann(energies: Seq[float], a: Seq[Seq[complex]], beta: float, statistics: Statistics = Statistics.fermion) -> LehmannResult
lehmann(energies: Seq[float], a: Seq[Seq[complex]], b: Seq[Seq[complex]], beta: float, statistics: Statistics = Statistics.fermion) -> LehmannResult
<zeleno/lehmann.hpp>
LehmannResult lehmann(std::span<const double> energies, const OperatorTable &a, const OperatorTable &b, double beta, Statistics statistics = Statistics::fermion)
LehmannResult lehmann(std::span<const double> energies, const OperatorTable &a, double beta, Statistics statistics = Statistics::fermion)
```

[Atomic response](../examples/atomic-response/): `z.lehmann([0, -u / 2, -u / 2, 0], d, beta)`.

### logarithmic_grid

Symmetric bin edges including zero and +/-bandwidth. Insert shells interior edges per side at bandwidth times lambda to the power -(j+twist), starting with j=0.

```text
logarithmic_grid(bandwidth: float, lambda_: float, shells: int, twist: float = 1.0) -> Array[float64]
<zeleno/discretization.hpp>
std::vector<double> logarithmic_grid(double bandwidth, double lambda, unsigned shells, double twist = 1.)
```

[From bath levels to a chain](../examples/bath-chain/): `z.logarithmic_grid(d, lam, int(n))`.

### low_energy

Fit Re Sigma and -Im Sigma against frequency and frequency squared inside the half-width. Points must straddle zero. Return residue, damping and residual.

```text
low_energy(omega: Seq[float], sigma: Seq[complex], half_width: float, fit: SlopeFit = SlopeFit.linear) -> LowEnergy
<zeleno/analysis.hpp>
LowEnergy low_energy(std::span<const double> omega, std::span<const Complex> sigma, double half_width, SlopeFit fit = SlopeFit::linear)
```

[Quasiparticle errors](../examples/fit-errors/): `z.low_energy(w, (1 / g0 - 1 / bins).mean(axis=0), 0.375)`.

### low_energy_secant

Use the nearest samples on both sides of zero to estimate Z and the damping at zero without a polynomial fit.

```text
low_energy_secant(omega: Seq[float], sigma: Seq[complex]) -> LowEnergySecant
<zeleno/analysis.hpp>
LowEnergySecant low_energy_secant(std::span<const double> omega, std::span<const Complex> sigma)
```

[Fermi liquid](../examples/low-energy/): `low_energy_secant(w[off], sigma[off])`.

### matrix_bath_poles

Find inverse residues of a normalized matrix spectral measure in its gaps, optionally restricting the search interval.

```text
matrix_bath_poles(spectrum: MatrixSpectrum, gap: tuple[float, float] | None = None, normalization_tolerance: float = 1e-10) -> list[MatrixPole]
<zeleno/matrix_spectrum.hpp>
std::vector<MatrixPole> matrix_bath_poles(const MatrixSpectrum &s, std::optional<std::pair<double,double>> gap = {}, double normalization_tolerance = 1e-10)
```

[Two impurity orbitals](../examples/matrix-poles/): `z.matrix_bath_poles(local)`.

### matrix_bound_states

Find isolated Dyson poles and matrix residues in an open continuum gap. Supply a Hermitian local Hamiltonian including static terms and positive dynamic spectral measures.

```text
matrix_bound_states(level: Matrix, hybridization: MatrixSpectrum, lower: float, upper: float, self_energy: MatrixSpectrum | None = None) -> list[MatrixPole]
<zeleno/matrix_spectrum.hpp>
std::vector<MatrixPole> matrix_bound_states(const Matrix &level, const MatrixSpectrum &hybridization, double lower, double upper, const std::optional<MatrixSpectrum> &self_energy = {})
```

[Andreev bound states](../examples/matrix-andreev/): `z.matrix_bound_states(h, bath, -d, d)`.

### matrix_check_causality

Minimum Pick eigenvalue for upper-half-plane samples. Optional absolute errors are norm bounds per sample. Inconclusive means that perturbations can affect the decision.

```text
matrix_check_causality(points: Seq[complex], values: Seq[Matrix], errors: Seq[float] = [], atol: float = 0.0) -> Finding
<zeleno/matrix_causality.hpp>
Finding matrix_check_causality(std::span<const Complex> points, std::span<const Matrix> values, std::span<const double> errors = {}, double atol = 0.)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_check_causality(points, values)`.

### matrix_check_joint

Test one positive measure against upper-half-plane values and moments from M0. Remove static terms first. Absolute norm bounds apply separately to samples and moments. A pass is necessary, not sufficient; scale energies before forming high orders.

```text
matrix_check_joint(points: Seq[complex], values: Seq[Matrix], moments: Seq[Matrix], support: tuple[float, float] | None = None, errors: Seq[float] = [], moment_errors: Seq[float] = [], atol: float = 0.0) -> list[Finding]
<zeleno/matrix_causality.hpp>
Report matrix_check_joint(std::span<const Complex> points, std::span<const Matrix> values, std::span<const Matrix> moments, std::optional<Interval> support = {}, std::span<const double> errors = {}, std::span<const double> moment_errors = {}, double atol = 0.)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_check_joint(points, values, [d.moment(k) for k in range(3)], atol=1e-12)`.

### matrix_check_moments

Check Hermiticity and Hankel positivity from M0 onward. A finite support interval adds localizing matrices. Use consistent energy scaling for the moments and the interval.

```text
matrix_check_moments(moments: Seq[Matrix], support: tuple[float, float] | None = None, errors: Seq[float] = [], atol: float = 0.0) -> list[Finding]
<zeleno/matrix_causality.hpp>
Report matrix_check_moments(std::span<const Matrix> moments, std::optional<Interval> support = {}, std::span<const double> errors = {}, double atol = 0.)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_check_moments(m, (-1, 2))`.

### matrix_check_samples

Compare real and complex samples to one supplied GF. Test the absolute or Frobenius residual at each point against atol plus its absolute measurement error.

```text
matrix_check_samples(g: MatrixGF, points: Seq[complex], values: Seq[Matrix], errors: Seq[float] = [], atol: float = 1e-10) -> list[Finding]
<zeleno/matrix_causality.hpp>
Report matrix_check_samples(const MatrixGF &g, std::span<const Complex> points, std::span<const Matrix> values, std::span<const double> errors = {}, double atol = 1e-10)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_check_samples(z.MatrixGF(d), points, values)`.

### matrix_check_symmetry

Check a declared orbital or spin symmetry by the largest Frobenius norm of the commutator with a fixed unitary matrix on the supplied mesh.

```text
matrix_check_symmetry(omega: Seq[float], values: Seq[Matrix], unitary: Matrix, atol: float = 1e-10) -> Finding
<zeleno/matrix_causality.hpp>
Finding matrix_check_symmetry(std::span<const double> omega, std::span<const Matrix> values, const Matrix &unitary, double atol = 1e-10)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_check_symmetry(points.imag, values, swap)`.

### matrix_completed_boson_time

Include matrix commutator tails and subtract an optional static correlation matrix of matching dimension.

```text
matrix_completed_boson_time(spectrum: MatrixSpectrum, tau: float, beta: float, coefficients: Seq[Matrix], static_weight: Matrix | None = None, atol: float = 1e-11) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix matrix_completed_boson_time(const MatrixSpectrum &s, double tau, double beta, std::span<const Matrix> coefficients, const std::optional<Matrix> &static_weight = {}, double atol = 1e-11)
```

[Matrix completion](../examples/matrix-thermal/): `z.matrix_completed_boson_time(boson, beta / 2, beta, d)`.

### matrix_completed_imaginary_time

Return the fermion correlation matrix at tau including exterior inverse powers of energy.

```text
matrix_completed_imaginary_time(spectrum: MatrixSpectrum, tau: float, beta: float, coefficients: Seq[Matrix], atol: float = 1e-11) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix matrix_completed_imaginary_time(const MatrixSpectrum &s, double tau, double beta, std::span<const Matrix> coefficients, double atol = 1e-11)
```

[Matrix completion](../examples/matrix-thermal/): `z.matrix_completed_imaginary_time(fermion, beta, beta, c)`.

### matrix_completed_occupation

Include integrable matrix density tails in the equal-time fermion correlation matrix at the supplied temperature.

```text
matrix_completed_occupation(spectrum: MatrixSpectrum, temperature: float, coefficients: Seq[Matrix], atol: float = 1e-11) -> Matrix
<zeleno/matrix_spectrum.hpp>
Matrix matrix_completed_occupation(const MatrixSpectrum &s, double temperature, std::span<const Matrix> coefficients, double atol = 1e-11)
```

[Matrix completion](../examples/matrix-thermal/): `z.matrix_completed_occupation(fermion, 1 / beta, c)`.

### matrix_completed_transform

Add exterior matrix density coefficients in ascending inverse powers and an optional constant matrix to the resolvent.

```text
matrix_completed_transform(spectrum: MatrixSpectrum, z: complex, coefficients: Seq[Matrix], constant: Matrix | None = None) -> MatrixCompletedTransform
<zeleno/matrix_spectrum.hpp>
CompletedTransform<Matrix> matrix_completed_transform(const MatrixSpectrum &s, Complex z, std::span<const Matrix> coefficients, const std::optional<Matrix> &constant = {})
```

[Matrix completion](../examples/matrix-thermal/): `z.matrix_completed_transform(fermion, 1j, c)`.

### matrix_discretize

Match matrix mass and first moment in each connected bin. Retain explicit poles.

```text
matrix_discretize(spectrum: MatrixSpectrum, edges: Seq[float]) -> MatrixSpectrum
<zeleno/matrix_chain.hpp>
MatrixSpectrum matrix_discretize(const MatrixSpectrum &s, std::span<const double> edges)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_discretize(s, [-1, 1])`.

### matrix_dyson

Solve (I - g0 sigma) G = g0 in a common orbital basis. The result includes the reciprocal condition estimate, residual and cancellation factor for I - g0 sigma. A singular system raises an exception.

```text
matrix_dyson(g0: Matrix, sigma: Matrix) -> MatrixDysonResult
<zeleno/matrix.hpp>
MatrixDysonResult matrix_dyson(const Matrix &g0, const Matrix &sigma)
```

[Coupled orbitals](../examples/matrix-orbitals/): `z.matrix_dyson(g0, hopping)`.

### matrix_fermion_boson

Contract the fermion-boson diagram with V and its adjoint. The static matrix uses the boson basis.

```text
matrix_fermion_boson(a: MatrixSpectrum, b: MatrixSpectrum, vertex: Matrix, temperature: float, static_weight: Matrix | None = None, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> MatrixSpectrum
<zeleno/matrix_diagrams.hpp>
MatrixSpectrum matrix_fermion_boson(const MatrixSpectrum &a, const MatrixSpectrum &b, const Matrix &vertex, double temperature, const std::optional<Matrix> &static_weight = {}, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Interference at a complex vertex](../examples/matrix-vertex/): `z.matrix_fermion_boson(y, y, v, 0)`.

### matrix_hybridization

Compute Delta = zeta - inv(g) by solving g Delta = g zeta - I with compensated products. Report conditioning of g, solve residual and cancellation in the inverse difference.

```text
matrix_hybridization(zeta: Matrix, g: Matrix) -> MatrixEstimate
<zeleno/matrix.hpp>
MatrixEstimate matrix_hybridization(const Matrix &zeta, const Matrix &g)
```

[Two-orbital dimer](../examples/matrix-bath/): `z.matrix_hybridization(a, g)`.

### matrix_improved_self_energy

Compute hartree + composite - left inv(g) right without commuting factors. Supply the full composite matrix.

```text
matrix_improved_self_energy(hartree: Matrix, g: Matrix, left: Matrix, right: Matrix, composite: Matrix) -> MatrixEstimate
<zeleno/matrix.hpp>
MatrixEstimate matrix_improved_self_energy(const Matrix &hartree, const Matrix &g, const Matrix &left, const Matrix &right, const Matrix &composite)
```

[Auxiliary level](../examples/matrix-dyson/): `z.matrix_improved_self_energy(np.zeros_like(g), g, left, right, c)`.

### matrix_lattice_hybridization

Form second - left inv(g) right from centered lattice correlators. Preserve matrix ordering and inspect the cancellation factor.

```text
matrix_lattice_hybridization(g: Matrix, left: Matrix, right: Matrix, second: Matrix) -> MatrixEstimate
<zeleno/matrix.hpp>
MatrixEstimate matrix_lattice_hybridization(const Matrix &g, const Matrix &left, const Matrix &right, const Matrix &second)
```

[Two-orbital dimer](../examples/matrix-bath/): `z.matrix_lattice_hybridization(g, t @ odd, odd @ t, t @ g @ t)`.

### matrix_lehmann

Construct all operator-pair spectra in the energy eigenbasis, conjugating the second amplitude. The axes index the supplied operators. Infinite beta gives equal weights within the ground space.

```text
matrix_lehmann(energies: Seq[float], operators: Seq[Matrix], beta: float, statistics: Statistics = Statistics.fermion) -> MatrixLehmannResult
<zeleno/matrix_lehmann.hpp>
MatrixLehmannResult matrix_lehmann(std::span<const double> energies, std::span<const Matrix> operators, double beta, Statistics statistics = Statistics::fermion)
```

[Orbital Lehmann representation](../examples/matrix-lehmann/): `z.matrix_lehmann([0, a, b, a + b], ops, beta)`.

### matrix_particle_hole

Particle-hole correlation with V (A transpose tensor B) V dagger; last orbital index fastest.

```text
matrix_particle_hole(a: MatrixSpectrum, b: MatrixSpectrum, vertex: Matrix, temperature: float, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> MatrixLehmannResult
<zeleno/matrix_diagrams.hpp>
MatrixLehmannResult matrix_particle_hole(const MatrixSpectrum &a, const MatrixSpectrum &b, const Matrix &vertex, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Interference at a complex vertex](../examples/matrix-vertex/): `z.matrix_particle_hole(x, y, v, 0)`.

### matrix_particle_pair

Ordered particle-particle correlation with V (A tensor B) V dagger. Include exchange in V.

```text
matrix_particle_pair(a: MatrixSpectrum, b: MatrixSpectrum, vertex: Matrix, temperature: float, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> MatrixLehmannResult
<zeleno/matrix_diagrams.hpp>
MatrixLehmannResult matrix_particle_pair(const MatrixSpectrum &a, const MatrixSpectrum &b, const Matrix &vertex, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Interference at a complex vertex](../examples/matrix-vertex/): `z.matrix_particle_pair(y, y, v, 0)`.

### matrix_second_order

Dynamic diagram with V (A tensor B tensor C transpose) V dagger. Include interaction amplitudes in V.

```text
matrix_second_order(a: MatrixSpectrum, b: MatrixSpectrum, c: MatrixSpectrum, vertex: Matrix, temperature: float, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> MatrixSpectrum
<zeleno/matrix_diagrams.hpp>
MatrixSpectrum matrix_second_order(const MatrixSpectrum &a, const MatrixSpectrum &b, const MatrixSpectrum &c, const Matrix &vertex, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Interference at a complex vertex](../examples/matrix-vertex/): `z.matrix_second_order(y, y, x, u, 0)`.

### matrix_self_energy

Solve for inv(g0) - inv(g) in the given orbital order with conditioning and cancellation diagnostics.

```text
matrix_self_energy(g0: Matrix, g: Matrix) -> MatrixEstimate
<zeleno/matrix.hpp>
MatrixEstimate matrix_self_energy(const Matrix &g0, const Matrix &g)
```

[Auxiliary level](../examples/matrix-dyson/): `z.matrix_self_energy(g0, g)`.

### matrix_star

Factor each positive matrix residue on its numerical range.

```text
matrix_star(spectrum: MatrixSpectrum) -> MatrixStar
<zeleno/matrix_chain.hpp>
MatrixStar matrix_star(const MatrixSpectrum &s)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_star(d)`.

### matrix_to_chain

Block Lanczos with at least two orthogonalization passes and relative SVD deflation. Supply a star or matrix spectrum; specify the number of blocks for a continuum.

```text
matrix_to_chain(spectrum: MatrixSpectrum, sites: int = 0, rank_tol: float = 1e-13) -> BlockChain
matrix_to_chain(spectrum: MatrixStar, sites: int = 0, rank_tol: float = 1e-13) -> BlockChain
<zeleno/matrix_chain.hpp>
BlockChain matrix_to_chain(const MatrixStar &star, size_t sites = 0, double rank_tol = 1e-13)
BlockChain matrix_to_chain(const MatrixSpectrum &s, size_t sites = 0, double rank_tol = 1e-13)
```

[Rank loss in a block chain](../examples/matrix-block-chain/): `z.matrix_to_chain(star)`.

### matsubara

Return real omega_n in energy units for integer n and positive inverse temperature beta. Multiply by 1j for the complex argument.

```text
matsubara(n: int, beta: float, statistics: Statistics = Statistics.fermion) -> float
<zeleno/common.hpp>
double matsubara(int n, double beta, Statistics statistics = Statistics::fermion)
```

[Moment convergence](../examples/moment-convergence/): `z.matsubara(j, beta)`.

### matsubara_grid

Return i omega_n for count positive frequencies plus zero for bosons. Full grids prepend negative frequencies in increasing order.

```text
matsubara_grid(count: int, beta: float, statistics: Statistics = Statistics.fermion, full: bool = False) -> Array[complex128]
<zeleno/fourier.hpp>
std::vector<Complex> matsubara_grid(int count, double beta, Statistics statistics = Statistics::fermion, bool full = false)
```

[Hubbard atom](../examples/hubbard-atom/): `matsubara_grid(int(count), beta)`.

### matsubara_sum

Evaluate the equal-time 0-minus Matsubara sum including the factor 1/beta and half the leading moment. Supply the full ordered mesh and up to 17 moments starting at 1/z, or a GF with automatic moments. An explicit empty moment list gives the uncorrected symmetric sum.

```text
matsubara_sum(values: Seq[complex], beta: float, moments: Seq[complex], statistics: Statistics = Statistics.fermion) -> complex
matsubara_sum(g: MatsubaraGF, moments: Seq[complex]) -> complex
matsubara_sum(g: GF, beta: float, count: int = 128, moments: int = 8, statistics: Statistics = Statistics.fermion) -> complex
<zeleno/sums.hpp>
Complex matsubara_sum(std::span<const Complex> values, double beta, std::span<const Complex> moments, Statistics statistics = Statistics::fermion)
Complex matsubara_sum(const MatsubaraGF &g, std::span<const Complex> moments)
Complex matsubara_sum(const GF &g, double beta, int count = 128, unsigned moments = 8, Statistics statistics = Statistics::fermion)
```

[Atomic response](../examples/atomic-response/): `z.matsubara_sum(g, beta)`.

### matsubara_sum_product

Sum a(z)b(z) at 0-minus with tail coefficients obtained by multiplying the Laurent expansions. The product must decay at infinity.

```text
matsubara_sum_product(a: GF, b: GF, beta: float, count: int = 128, moments: int = 8, statistics: Statistics = Statistics.fermion) -> complex
<zeleno/sums.hpp>
Complex matsubara_sum_product(const GF &a, const GF &b, double beta, int count = 128, unsigned moments = 8, Statistics statistics = Statistics::fermion)
```

[Atomic response](../examples/atomic-response/): `z.matsubara_sum_product(g, sigma, beta)`.

### matsubara_values

Validate real omega_n and paired samples against beta and statistics. Return the full mesh values; positive_conjugate requires scalar reflection symmetry and a real Bose zero mode.

```text
matsubara_values(omega: Seq[float], values: Seq[complex], beta: float, statistics: Statistics = Statistics.fermion, layout: MatsubaraLayout = MatsubaraLayout.full, rtol: float = 1e-10) -> Array[complex128]
<zeleno/fourier.hpp>
std::vector<Complex> matsubara_values(std::span<const double> omega, std::span<const Complex> values, double beta, Statistics statistics = Statistics::fermion, MatsubaraLayout layout = MatsubaraLayout::full, double rtol = 1e-10)
```

[Hubbard atom](../examples/hubbard-atom/): `matsubara_values(np.imag(iw), [s(v) for v in iw], beta, layout=MatsubaraLayout.positive_conjugate)`.

### moment_distance

Maximum absolute discrepancy in moments of (E-origin)/scale starting at order zero.

```text
moment_distance(a: Spectrum, b: Spectrum, orders: int = 4, scale: float = 1.0, origin: float = 0.0) -> float
<zeleno/distance.hpp>
double moment_distance(const Spectrum &a, const Spectrum &b, unsigned orders = 4, double scale = 1., double origin = 0.)
```

[From bath levels to a chain](../examples/bath-chain/): `z.moment_distance(bath, gauss, 4)`.

### nambu_rotate

Rotate the particle and hole sectors of an even square matrix by opposite half-angles. Phase is in radians.

```text
nambu_rotate(f: Matrix, phase: float) -> Matrix
<zeleno/matrix.hpp>
Matrix nambu_rotate(const Matrix &f, double phase)
```

[Singlet projectors](../examples/matrix-nambu/): `z.nambu_rotate(r.spectrum.poles[1].weight, np.pi / 2)`.

### negative_weight

Integrate max(-A, 0) for the real piecewise linear density A on the supplied mesh. Split panels at zero crossings. The returned weight is nonnegative; no tails are added.

```text
negative_weight(energy: Seq[float], density: Seq[float]) -> float
<zeleno/analysis.hpp>
double negative_weight(std::span<const double> x, std::span<const double> a)
double negative_weight(std::span<const double> x, std::span<const Complex> a)
```

[Threshold scan](../examples/gap-test/): `z.negative_weight(x, hard - soft)`.

### nrg_broaden

Return the NRG crossover density at omega using dimensionless alpha and a positive energy scale omega0. Choose peak or output crossover explicitly.

```text
nrg_broaden(poles: Seq[Pole], omega: Seq[float], alpha: float, omega0: float, crossover: Crossover, accumulation: float = 0.0) -> Array[complex128]
<zeleno/nrg.hpp>
std::vector<Complex> nrg_broaden(std::span<const Pole> poles, std::span<const double> omega, double alpha, double omega0, Crossover crossover, double accumulation = 0)
```

[NRG to occupation](../examples/nrg-observables/): `z.nrg_broaden(lines, w, 0.25, 0.02, z.Crossover.peak)`.

### nrg_broaden_file

Stream native binary double pairs or complex-weight triples in bounded chunks and evaluate the NRG kernel at the requested frequencies.

```text
nrg_broaden_file(path: str, omega: Seq[float], alpha: float, omega0: float, crossover: Crossover, accumulation: float = 0.0, complex_weights: bool = False, chunk_size: int = 16384, workers: int = 1) -> Array[complex128]
<zeleno/nrg.hpp>
std::vector<Complex> nrg_broaden_file(const std::string &path, std::span<const double> omega, double alpha, double omega0, Crossover crossover, double accumulation = 0., bool complex_weights = false, size_t chunk_size = 16384, size_t workers = 1)
```

[NRG spectral files](../examples/nrg-files/): `z.nrg_broaden_file(str(binary), *args, chunk_size=1, workers=2)`.

### nrg_convolve

Convolve the spectral density on its original mesh by NRG cell quadrature with energy scale sigma.

```text
nrg_convolve(omega: Seq[float], density: Seq[complex], sigma: float, kernel: Convolution) -> Array[complex128]
<zeleno/nrg.hpp>
std::vector<Complex> nrg_convolve(std::span<const double> omega, std::span<const Complex> density, double sigma, Convolution kernel)
```

[Triangular density](../examples/thermal-mesh/): `z.nrg_convolve(w, a, width, z.Convolution.fermi_derivative)`.

### occupation_bounds

Bound occupation from consecutive positive fermionic samples starting at pi/beta and an upper bound on M2 about the chemical potential. Errors and first_error are absolute bounds.

```text
occupation_bounds(values: Seq[complex], beta: float, second_moment: float, first_moment: float | None = None, errors: Seq[float] = [], mass: float = 1.0, first_error: float = 0.0) -> tuple[float, float]
<zeleno/bounds.hpp>
Interval occupation_bounds(std::span<const Complex> values, double beta, double second_moment, std::optional<double> first_moment = {}, std::span<const double> errors = {}, double mass = 1., double first_error = 0.)
```

[Observable bounds](../examples/spectral-bounds/): `z.occupation_bounds(lines(iw), 8, 0.7, first_moment=0.4)`.

### particle_hole

Retarded particle-hole commutator at F-E with weight f(E)-f(F). Equal energies contribute to static_weight. Its bosonic Matsubara transform has the opposite sign to bubble.

```text
particle_hole(a: Spectrum, b: Spectrum, temperature: float, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> LehmannResult
<zeleno/diagrams.hpp>
LehmannResult particle_hole(const Spectrum &a, const Spectrum &b, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Diagrams for a single level](../examples/local-diagrams/): `z.particle_hole(a, a, t)`.

### particle_pair

Ordered particle-particle commutator at E+F with weight 1-f(E)-f(F) and separate static_weight.

```text
particle_pair(a: Spectrum, b: Spectrum, temperature: float, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> LehmannResult
<zeleno/diagrams.hpp>
LehmannResult particle_pair(const Spectrum &a, const Spectrum &b, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Diagrams for a single level](../examples/local-diagrams/): `z.particle_pair(a, a, t)`.

### pick_disk

Constrain one new scalar upper-half-plane value given exact samples and positive spectral mass. Remove static terms. Empty samples give the mass-only disk. The known joint Gram matrix must be numerically positive definite; singular or unresolved inputs raise ValueError. The radius does not include sample uncertainty or roundoff.

```text
pick_disk(points: Seq[complex], values: Seq[complex], target: complex, mass: float = 1.0) -> PickDisk
<zeleno/causality.hpp>
PickDisk pick_disk(std::span<const Complex> points, std::span<const Complex> values, Complex target, double mass = 1.)
```

[Pick and moment tests](../examples/causal-samples/): `z.pick_disk([1j], [-0.5j], 3j)`.

### pick_witness

Test the scalar Pick inequality along a minimum eigenvector of the supplied samples. Absolute error bounds apply to each complex sample. Failure excludes every allowed correction. A pass applies only to this direction. The absolute tolerance is in quadratic-form units.

```text
pick_witness(points: Seq[complex], values: Seq[complex], errors: Seq[float] = [], atol: float = 0.0) -> PickWitness
<zeleno/causality.hpp>
PickWitness pick_witness(std::span<const Complex> points, std::span<const Complex> values, std::span<const double> errors = {}, double atol = 0.)
```

[Pick and moment tests](../examples/causal-samples/): `z.pick_witness(points, values, [error, error])`.

### project_damping

Raise damping eigenvalues below floor, preserving the Hermitian part. Return the original minimum and correction norm.

```text
project_damping(f: Matrix, floor: float = 0.0) -> Projection
<zeleno/matrix.hpp>
Projection project_damping(const Matrix &f, double floor = 0)
```

[Matrix causality](../examples/matrix/): `project_damping(g)`.

### propagate

Apply a function to paired Jackknife results and fixed arguments.

```text
propagate(estimator, *inputs) -> Jackknife
```

[Quasiparticle errors](../examples/fit-errors/): `z.propagate(lambda pair: pair[0] * pair[1], fit)`.

### propagate_dyson

Compute G (inverse=False) or Sigma (inverse=True) on a common mesh.

```text
propagate_dyson(g0, other, *, inverse: bool = False, matrix: bool = False) -> Jackknife
```

[Quasiparticle errors](../examples/fit-errors/): `z.propagate_dyson(g0, z.jackknife_mean(bins), inverse=True)`.

### propagate_low_energy

Propagate a fixed-window fit, returning [Z, damping] and their joint statistics.

```text
propagate_low_energy(omega, sigma, half_width: float, fit=SlopeFit.linear) -> Jackknife
```

[Quasiparticle errors](../examples/fit-errors/): `z.propagate_low_energy(w, sigma, 0.375)`.

### propagate_transform

Propagate a scalar continuum and optional exterior density through its Cauchy transform.

```text
propagate_transform(energy, density, frequencies, *, interpolation=Interpolation.linear, coefficients=None, constant=0.0) -> Jackknife
```

[Threshold scan](../examples/gap-test/): `z.propagate_transform(x, z.jackknife_mean(bins), [0.5j])`.

### read_bins

Read native double pairs or triples (energy, Re weight[, Im weight]). The quantity must be residue.

```text
read_bins(path: str | PathLike, *, complex_weights: bool = False, conventions: Conventions | None = None) -> Spectrum
```

[NRG spectral files](../examples/nrg-files/): `z.read_bins(binary)`.

### read_density

Read an energy and a real or complex density. Reject a different declared quantity, e.g. damping.

```text
read_density(path: str | PathLike, *, conventions: Conventions | None = None) -> Spectrum
```

[Bethe DMFT step](../examples/bethe-step/): `z.read_density('input.dat')`.

### read_gf

Read a scalar table with domain, statistics, eta or beta and optional v2 conventions. The three columns are coordinate, real part and imaginary part.

```text
read_gf(path: str | PathLike) -> RealFrequencyGF | MatsubaraGF | ImaginaryTimeGF
<zeleno/samples.hpp>
SampledGF read_gf(const std::string &path)
```

[Sampled functions](../examples/sampled/): `z.read_gf(path)`.

### read_nrg_h5

Read an NRG Ljubljana version-1 HDF5 spectrum, including both quadratures.

```text
read_nrg_h5(path: str | PathLike) -> NRGSpectrum
```

[NRG spectral files](../examples/nrg-files/): `z.read_nrg_h5(archive)`.

### read_spectrum

Read an entire scalar or matrix spectral measure, optionally returning (spectrum, metadata).
If expected is given, require the stored labels to match those conventions exactly.
Paths ending in .h5 or .hdf5 use HDF5; all others use the C++ text format.

```text
read_spectrum(path: str | PathLike, *, with_metadata: bool = False, expected: Conventions | None = None)
<zeleno/spectrum_io.hpp>
template<class Measure = Spectrum> Measure read_spectrum(std::istream &input, SpectrumMetadata *metadata = nullptr)
template<class Measure = Spectrum> Measure read_spectrum(const std::string &path, SpectrumMetadata *metadata = nullptr)
```

[Two-band semiconductor](../examples/hard-gap/): `z.read_spectrum(path, with_metadata=True, expected=c)`.

### read_tdnrg

Read the six-column text file tdnrg_spec_<name>.bin, preserving both quadratures.

```text
read_tdnrg(path: str | PathLike) -> Quench
```

[Two-site quench](../examples/quench/): `read_tdnrg(path)`.

### reconstruct_matrix_spectrum

Fit positive semidefinite matrix weights at fixed energies subject to matrix moments. Nambu mode requires reflection-paired data in particle-then-hole order.

```text
reconstruct_matrix_spectrum(spectrum: MatrixSpectrum, moments: Seq[Matrix], errors: Seq[float] = [], nambu: bool = False, atol: float = 1e-11, limit: int = 10000) -> MatrixReconstruction
<zeleno/matrix_reconstruction.hpp>
Reconstruction<MatrixSpectrum> reconstruct_matrix_spectrum(const MatrixSpectrum &input, std::span<const Matrix> moments, std::span<const double> errors = {}, bool nambu = false, double atol = 1e-11, size_t limit = 10000)
```

[Singlet projectors](../examples/matrix-nambu/): `z.reconstruct_matrix_spectrum(raw, [unit], nambu=True, atol=1e-14)`.

### reconstruct_spectrum

Fit nonnegative band prefactors and pole residues at fixed energies subject to moment constraints. Optional standard errors specify diagonal weights. Infeasibility or nonconvergence raises an exception.

```text
reconstruct_spectrum(spectrum: Spectrum, moments: Seq[float], errors: Seq[float] = [], atol: float = 1e-11, limit: int = 10000) -> Reconstruction
<zeleno/reconstruction.hpp>
Reconstruction<Spectrum> reconstruct_spectrum(const Spectrum &input, std::span<const double> moments, std::span<const double> errors = {}, double atol = 1e-11, size_t limit = 10000)
```

[Constrained reconstruction](../examples/reconstruction/): `z.reconstruct_spectrum(raw, [1.0, 0.0], sd, atol=1e-14)`.

### report_dict

Return a JSON-serializable record including unavailable tests.

```text
report_dict(report) -> dict
```

[Mixed spectrum](../examples/mixed-spectrum/): `report_dict(checks)`.

### resolution_scan

Compare named alternatives to one reference, retaining paired errors of the shifts.

```text
resolution_scan(reference, **variants) -> dict[str, ResolutionShift]
```

[Spectral resolution](../examples/resolution/): `z.resolution_scan(ref, binning=observable(z.bin_poles(lines, x)), interpolation=observable(method=z.Interpolation.steffen), broadening=observable(width=0.65), exterior=observable(tail=True))`.

### scan_low_energy

Fit successively wider frequency intervals with distinct sample sets. Select the widest interval for which the last three estimates of Z agree within z_tolerance.

```text
scan_low_energy(omega: Seq[float], sigma: Seq[complex], half_widths: Seq[float], z_tolerance: float, fit: SlopeFit = SlopeFit.linear) -> LowEnergyScan
<zeleno/analysis.hpp>
LowEnergyScan scan_low_energy(std::span<const double> omega, std::span<const Complex> sigma, std::span<const double> half_widths, double z_tolerance, SlopeFit fit = SlopeFit::linear)
```

[Fit-window dependence](../examples/measured-sigma/): `z.scan_low_energy(w, sigma, widths, 0.001)`.

### scan_self_energy

Report negative retarded damping and its minimum on omega. Apply the nonnegative damping floor only to a separate copy.

```text
scan_self_energy(omega: Seq[float], sigma: Seq[complex], floor: float = 0.0) -> SelfEnergyScan
<zeleno/estimators.hpp>
SelfEnergyScan scan_self_energy(std::span<const double> omega, std::span<const Complex> sigma, double floor = 0.)
```

[Self-energy estimators](../examples/estimator-comparison/): `z.scan_self_energy(w, f / g)`.

### second_order

Dynamic second-order self-energy spectrum with transfer E+F-H. Includes interaction squared, both occupation channels and no static Hartree term.

```text
second_order(a: Spectrum, b: Spectrum, c: Spectrum, interaction: float, temperature: float, atol: float = 1e-08, rtol: float = 1e-05, max_points: int = 100000) -> Spectrum
<zeleno/diagrams.hpp>
Spectrum second_order(const Spectrum &a, const Spectrum &b, const Spectrum &c, double interaction, double temperature, double atol = 1e-8, double rtol = 1e-5, size_t max_points = 100000)
```

[Diagrams for a single level](../examples/local-diagrams/): `z.second_order(a, a, a, u, t)`.

### self_energy

Compute Sigma = 1/g0 - 1/g and cancellation factors pointwise. Subtract nearby inputs before inversion; zero propagators are singular.

```text
self_energy(g0: Seq[complex], g: Seq[complex]) -> DysonSeries
self_energy(g0: complex, g: complex) -> DysonResult
<zeleno/dyson.hpp>
DysonResult self_energy(Complex g0, Complex g)
DysonSeries self_energy(std::span<const Complex> g0, std::span<const Complex> g)
```

[Dyson cancellation](../examples/dyson-grid/): `z.self_energy(g0, g)`.

### semicircle

Evaluate the normalized semicircular resolvent of half-bandwidth D, retarded for real z.

```text
semicircle(z: complex, D: float = 1.0) -> complex
<zeleno/hilbert.hpp>
Complex semicircle(Complex z, double D = 1)
```

[Bethe DMFT step](../examples/bethe-step/): `z.semicircle(q)`.

### separate_bath_poles

Match energies in the same physical frequency variable, subtract self-energy residues and classify differences using the absolute residue resolution.

```text
separate_bath_poles(inverse: Seq[Pole], self_energy: Seq[Pole], energy_tolerance: float = 0.0, resolution: float = 0.0) -> list[BathSeparation]
<zeleno/bath.hpp>
std::vector<BathSeparation> separate_bath_poles(std::span<const Pole> inverse, std::span<const Pole> self_energy, double energy_tolerance = 0, double resolution = 0)
```

[Pole separation](../examples/pole-separation/): `z.separate_bath_poles(z.bath_poles(g), [z.Pole(0, s * s)])`.

### separate_matrix_bath_poles

Subtract matched local self-energy residues in the same basis and classify the remaining matrix bath weight against resolution.

```text
separate_matrix_bath_poles(inverse: Seq[MatrixPole], self_energy: Seq[MatrixPole], energy_tolerance: float = 0.0, resolution: float = 0.0) -> list[MatrixBathSeparation]
<zeleno/matrix_spectrum.hpp>
std::vector<MatrixBathSeparation> separate_matrix_bath_poles(std::span<const MatrixPole> inverse, std::span<const MatrixPole> self_energy, double energy_tolerance = 0, double resolution = 0)
```

[Two impurity orbitals](../examples/matrix-poles/): `z.separate_matrix_bath_poles(inverse, [sigma], energy_tolerance=1e-12)`.

### spectral_bounds

Enclose weights for a positive measure sampled at center + i eta. Supply absolute sample error bounds and optionally an upper bound on the second moment or support radius about center. Set isolated only if all weight except a possible central line lies at least radius away.

```text
spectral_bounds(eta: Seq[float], values: Seq[complex], radius: float, errors: Seq[float] = [], isolated: bool = False, mass: float = 1.0, second_moment: float | None = None, support_radius: float | None = None) -> SpectralBounds
<zeleno/bounds.hpp>
SpectralBounds spectral_bounds(std::span<const double> eta, std::span<const Complex> values, double radius, std::span<const double> errors = {}, bool isolated = false, double mass = 1., std::optional<double> second_moment = {}, std::optional<double> support_radius = {})
```

[Observable bounds](../examples/spectral-bounds/): `z.spectral_bounds([eta], [g], 1.0, isolated=True)`.

### spectral_distance

Integrate the absolute difference of real linear interpolants on the same grid, splitting segments at sign changes.

```text
spectral_distance(energy: Seq[float], a: Seq[float], b: Seq[float]) -> float
<zeleno/analysis.hpp>
double spectral_distance(std::span<const double> x, std::span<const double> a, std::span<const double> b)
double spectral_distance(std::span<const double> x, std::span<const Complex> a, std::span<const Complex> b)
```

[Threshold scan](../examples/gap-test/): `z.spectral_distance(x, hard, soft)`.

### spectral_self_energy

Reconstruct a scalar retarded self-energy from reciprocal correlators. Below crossover=(lo, hi) use the spectral Schur complement, above it the symmetric complex estimator, and reconstruct the real part by dispersion. For exact correlators the Schur complement is -1/(1/|Im Sigma| + 1/Gamma) with Gamma = Im(1/G) - |Im Sigma|, so lo must lie where |Im Sigma| << Gamma. The bounds must satisfy 0 < lo < hi.

```text
spectral_self_energy(omega: Seq[float], hartree: float, g: Seq[complex], f: Seq[complex], composite: Seq[complex], crossover: tuple[float, float], floor: float = 0.0, interpolation: Interpolation = Interpolation.linear, endpoint: KKEndpoint = KKEndpoint.physical) -> SelfEnergyScan
<zeleno/estimators.hpp>
SelfEnergyScan spectral_self_energy(std::span<const double> omega, double hartree, std::span<const Complex> g, std::span<const Complex> f, std::span<const Complex> composite, std::pair<double,double> crossover, double floor = 0., Interpolation interpolation = Interpolation::linear, KKEndpoint endpoint = KKEndpoint::physical)
```

[Self-energy estimators](../examples/estimator-comparison/): `z.spectral_self_energy(w, 1.0, g, f, 2 * f, crossover=(0.5, 2.0), endpoint=z.KKEndpoint.subtracted)`.

### suppression

Find the connected interval around zero where a nonnegative real density is at or below cutoff. Missing crossings are None, not evidence for a gap.

```text
suppression(energy: Seq[float], density: Seq[float], cutoff: float) -> Suppression
<zeleno/analysis.hpp>
Suppression suppression(std::span<const double> x, std::span<const double> a, double cutoff)
Suppression suppression(std::span<const double> x, std::span<const Complex> a, double cutoff)
```

[Threshold scan](../examples/gap-test/): `z.suppression(x, hard, level)`.

### tau_to_iw

Integrate the linear time interpolant from zero to beta=tau[-1] at integer Matsubara indices. Supply both one-sided endpoints.

```text
tau_to_iw(tau: Seq[float], values: Seq[complex], n: Seq[int], statistics: Statistics = Statistics.fermion) -> Array[complex128]
tau_to_iw(tau: Seq[float], values: Seq[complex], n: int, statistics: Statistics = Statistics.fermion) -> complex
<zeleno/fourier.hpp>
Complex tau_to_iw(std::span<const double> tau, std::span<const Complex> values, int n, Statistics statistics = Statistics::fermion)
std::vector<Complex> tau_to_iw(std::span<const double> tau, std::span<const Complex> values, std::span<const int> indices, Statistics statistics = Statistics::fermion)
```

[Matsubara round trip](../examples/iw-roundtrip/): `z.tau_to_iw(tau, gt, np.arange(8))`.

### thermal_convolve

Convolve a linear density with the negative Fermi derivative at temperature sigma on the original mesh.

```text
thermal_convolve(omega: Seq[float], density: Seq[complex], sigma: float) -> Array[complex128]
<zeleno/nrg.hpp>
std::vector<Complex> thermal_convolve(std::span<const double> omega, std::span<const Complex> density, double sigma)
```

[Triangular density](../examples/thermal-mesh/): `z.thermal_convolve(w, a, width)`.

### to_chain

Lanczos tridiagonalization with two reorthogonalization passes. Specify sites for a continuum; zero selects all distinct positive-weight levels of a pure pole spectrum.

```text
to_chain(spectrum: Spectrum, sites: int = 0) -> JacobiChain
<zeleno/discretization.hpp>
JacobiChain to_chain(const Spectrum &s, size_t sites = 0)
```

[From bath levels to a chain](../examples/bath-chain/): `z.to_chain(star)`.

### truncate_memory

Zero the real-time self-energy beyond a nonnegative lag cutoff, retaining initial correlations.

```text
truncate_memory(sigma: Contour, cutoff: float) -> Contour
<zeleno/contour.hpp>
Contour truncate_memory(const Contour &sigma, double cutoff)
```

[Coherent bath](../examples/memory/): `z.truncate_memory(sigma, cutoff)`.

### volterra

Solve X = source + kernel convolved with X by causal forward substitution on matching time triangles.

```text
volterra(source: TwoTime, kernel: TwoTime) -> TwoTime
<zeleno/contour.hpp>
TwoTime volterra(const TwoTime &source, const TwoTime &kernel)
```

[Coherent bath](../examples/memory/): `z.volterra(retarded(g.real), retarded(kernel.real))`.

### wasserstein_distance

Integrate the absolute difference of cumulative weights, including jumps. Inputs must be nonnegative with unit mass within mass_tolerance and are normalized separately.

```text
wasserstein_distance(a: Spectrum, b: Spectrum, atol: float = 1e-10, mass_tolerance: float = 1e-10) -> float
<zeleno/distance.hpp>
double wasserstein_distance(const Spectrum &a, const Spectrum &b, double atol = 1e-10, double mass_tolerance = 1e-10)
```

[From bath levels to a chain](../examples/bath-chain/): `z.wasserstein_distance(star, bath)`.

### write_gf

Write a scalar table with mesh metadata, using zeleno-v2 for annotated samples and v1 otherwise. Derived cancellation diagnostics are not serialized.

```text
write_gf(path: str | PathLike, samples: RealFrequencyGF | MatsubaraGF | ImaginaryTimeGF) -> None
<zeleno/samples.hpp>
void write_gf(std::ostream &output, const SampledGF &samples)
void write_gf(const std::string &path, const SampledGF &samples)
```

[Sampled functions](../examples/sampled/): `z.write_gf(path, gt)`.

### write_spectrum

Write all bands, edge powers, logarithm orders, active windows, poles and optional physical labels.
Pass Conventions for validated labels or a dictionary for arbitrary string metadata.
Use .h5 or .hdf5 for native HDF5 datasets (requires h5py); other paths use portable text.

```text
write_spectrum(path: str | PathLike, spectrum, *, metadata: dict[str, str] | Conventions | None = None) -> None
<zeleno/spectrum_io.hpp>
template<class Measure> void write_spectrum(std::ostream &output, const Measure &s, const SpectrumMetadata &metadata = {})
template<class Measure> void write_spectrum(const std::string &path, const Measure &s, const SpectrumMetadata &metadata = {})
```

[Two-band semiconductor](../examples/hard-gap/): `z.write_spectrum(path, s, metadata=c)`.

### z_average

Average transition weights over equally weighted twists. Empty runs enter the average with zero weight.

```text
z_average(runs: Seq[Seq[Pole]]) -> list[Pole]
<zeleno/nrg.hpp>
std::vector<Pole> z_average(std::span<const std::vector<Pole>> runs)
```

[NRG to occupation](../examples/nrg-observables/): `z.z_average(runs)`.

## C++ utilities

### read_table

Read one tuple per data row, with the numerical column types specified by template arguments. Comments begin with `#`. A missing, extra or nonfinite field is reported with the filename and line number.

```text
<zeleno/table.hpp>
template<class... Columns> std::vector<std::tuple<Columns...>> read_table(const std::string &path)
```

[Green's function algebra](../examples/gf-algebra/): `zeleno::read_table<double,double,double>("input.dat")`.

### band_root

Evaluate the branch of $\sqrt{z^2-D^2}$ asymptotic to $z$ at infinity, for a positive half-bandwidth $D$.

```text
<zeleno/hilbert.hpp>
Complex band_root(Complex z, double D)
```

[Three band shapes](../examples/band-shapes/): `zeleno::band_root(z,D)`.

## TRIQS exchange

### Samples

Literal mesh and values; trailing dimensions are in the original basis.

`mesh`, `data`, `name`, `points`, `conventions`.

```text
Samples(mesh, data: Array, name: str = "", conventions: Conventions | None = None)
```

### from_triqs

Copy a Gf or ordered blocks. With sampled=True return scalar mesh-aware objects.

Thermal meshes supply beta and statistics. Real meshes require explicit statistics
and eta in sampled mode because TRIQS does not record these in a real mesh.
For blocks supply common statistics and eta or a real_metadata mapping from
every real-frequency block name to its (statistics, eta) pair.
Pass Conventions for a Gf or a mapping of block names to Conventions for a BlockGf.

```text
from_triqs(g, *, sampled=False, statistics=None, eta=None, real_metadata=None, conventions=None)
```

[TRIQS archive](../examples/triqs/): `from_triqs(to_triqs({'up': samples, 'down': samples}))`.

### to_triqs

Build an owning Gf or BlockGf from Samples or scalar sampled objects without interpolation.

Imaginary-time meshes must be uniform. A real TRIQS mesh retains the frequencies
but does not store the imaginary offset or statistics. Use write_archive to retain conventions.

```text
to_triqs(samples)
```

[TRIQS archive](../examples/triqs/): `to_triqs(curve)`.

### read_archive

Read a native object and optional companion conventions. Real mesh metadata follows from_triqs.

```text
read_archive(path, key, *, sampled=False, statistics=None, eta=None, real_metadata=None)
```

[TRIQS archive](../examples/triqs/): `read_archive(path, 'G')`.

### write_archive

Create a native archive; store optional convention labels in a separate JSON string.

```text
write_archive(path, key, samples)
```

[TRIQS archive](../examples/triqs/): `write_archive(path, 'G', blocks['up'])`.
