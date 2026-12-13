# Broadening NRG spectra

The numerical renormalization group (NRG) produces a discrete set of transitions. Before smoothing, check the signed sum of the **integrated** weights. Broadening changes line shapes and generally changes higher moments. In particular a finite value of $A(0)$ after smoothing need not imply a continuum of low-energy states.

The routines below use the conventions of NRG Ljubljana's `broaden` tool. Include `<zeleno/nrg.hpp>` in C++ or `import zeleno as z` in Python. Use one energy unit for frequencies, temperatures and linear widths. The mesh contains the frequencies at which the density is requested. There is no implicit spin sum, band rescaling or normalization.

## What survives smoothing?

Suppose the operator pair is a canonical fermion. From the unbroadened bins calculate $\sum_j w_j$, $\sum_j e_jw_j$ and $\sum_j w_j f(e_j,T)$ before choosing a plotting mesh. These are checks on three different aspects of the calculation: completeness of the transitions, the energy origin and the filling. Broadening substitutes the integral of a kernel for the contribution of each individual line. For an observable with kernel $F$,

$$
O_{\rm smooth}-O_{\rm lines}
=\sum_j w_j\left[\int K(\omega,e_j) F(\omega)\thinspace d\omega-F(e_j)\right].
$$

Even a unit-area kernel need not preserve the occupation. For example, at zero temperature a positive-energy line contributes nothing before broadening. A Gaussian of width $b$ transfers a fraction $\mathrm{erfc}(e/b)/2$ below zero, about $0.07865$ at $e=b$. A logarithmic kernel restricted to its own half-axis gives zero in this test. At finite temperature even that restriction does not preserve the Fermi integral.

For a reproducible check, start with the [three native records](../examples/nrg-files/). They give mass 1 and first moment $-0.25$ in either representation. At $T=0$, the occupation is $0.50+0.25/2=0.625$. A zero mode assigned to a tiny **positive** energy in an ordinary histogram instead contributes nothing in that strict limit. At nonzero $T$ much greater than the bin energy the difference becomes small. Inspect the adaptive elastic record before interpreting a zero-temperature discrepancy.

## Twist averaging

`z_average(runs)` accepts one list of `Pole` objects per twist of the logarithmic discretization. It combines exactly coincident energies and divides the total weight at each energy by the number $N_z$ of runs. Empty lists count. The output is a list of poles sorted by increasing energy. Real, signed and complex weights are supported. For example, group the [crossover data](../examples/nrg-crossover/) by run index:

```python
import numpy as np
import zeleno as z

rows = np.loadtxt("examples/nrg-crossover/input.dat")
runs = [[z.Pole(e, w) for j, e, w in rows if j == i] for i in (1, 2)]
poles = z.z_average(runs)
omega = np.linspace(-1., 1., 2001)
a = z.nrg_broaden(poles, omega, alpha=.4, omega0=.1, crossover=z.Crossover.peak)
print(z.Spectrum(poles=poles).moment(0).real, a[1000].real)
```

The mass is 1 and the density at zero is approximately 2.03684. Only one run has a line at $0.05$, so its weight $0.3$ becomes $0.15$. With native files use `runs = [z.read_bins(f"{i}/spec.bin").poles for i in (1, 2)]` instead. Binary bins have no twist metadata. Check that the input files represent distinct twists of the same calculation with equal statistical weight. Do not mix individual runs and averages of several runs.

### Streaming native bins

For one large binary file use `nrg_broaden_file` to apply the fixed kernel below without constructing a `Pole` list for the entire file. Here we write the three records from the [file example](../examples/nrg-files/) and spell out the optional defaults:

```python
from tempfile import TemporaryDirectory
import numpy as np
import zeleno as z

with TemporaryDirectory() as tmp:
    path = f"{tmp}/spec.bin"
    np.loadtxt("examples/nrg-files/input.dat", usecols=(0, 1)).tofile(path)
    a = z.nrg_broaden_file(path, [-1., 0., 1.], .4, .1, z.Crossover.peak,
                           accumulation=0, complex_weights=False,
                           chunk_size=16384, workers=1)
    print(a[1].real)  # 0.25 / (0.1 * sqrt(pi))
```

Pass a path string. A record is two native doubles (energy and weight), or three (energy, real and imaginary parts of the weight) with `complex_weights=True`. A partial or nonfinite record raises an exception. An empty file contributes zero.

The routine keeps at most one chunk of records and compensated sums on the output mesh. `chunk_size` counts records. The order of the file is retained across chunks and each worker computes separate frequencies. For several equally weighted twists on a common mesh, average their broadened arrays using the same parameters. This uses linearity of the **fixed** kernel; it need not reproduce an adaptive width calculated from all twists together.

## Fixed logarithmic width and thermal crossover

`nrg_broaden(poles, omega, alpha, omega0, crossover, accumulation=0)` sums $w_i K(\omega,e_i)$. For $\omega$ and $e$ nonzero and of the same sign the logarithmic kernel is

$$
L_\alpha(\omega,e)=
\frac{\exp[-(\log|\omega/e|/\alpha-\alpha/4)^2]}
{\alpha\sqrt{\pi}\thinspace|\omega|}.
$$

It vanishes otherwise. The shift $\alpha/4$ distinguishes it from `broaden` with `Kernel.log_gaussian`. The dimensionless width $\alpha$ is positive. Write $G_{\omega_0}=\exp[-(\omega-e)^2/\omega_0^2]/(\omega_0\sqrt{\pi})$ for the low-energy Gaussian. Then

$$
K=h(x)L_\alpha+[1-h(x)]G_{\omega_0},\qquad
h(x)=\exp\left[-\left(\frac{\min(0,\log(|x|/\omega_0))}{\alpha}\right)^2\right],
\qquad h(0)=0 .
$$

Supply the positive energy $\omega_0$ explicitly. For `broaden` with a final positional argument `omega0_ratio` equal to $r$, use $\omega_0=rT$. Omitting that argument in the tool gives $10^{-9}T$. Choose the crossover argument explicitly:

- `Crossover.peak` (`-n`) uses $x=e$. Since the mixing fraction is constant during integration over $\omega$, the two unit-area kernels conserve the weight of each line on the full axis. An exact zero mode becomes a pure Gaussian.
- `Crossover.output` (the tool's default) uses $x=\omega$. The integral can differ from one. For example, a unit line at zero with $\alpha=0.4$ retains weight $0.67932335$ for any positive $\omega_0$.

These area statements assume `accumulation=0`. With `accumulation` set to $a>0$ (`-a`), replace $|\omega|,|e|$ by $|\omega|-a,|e|-a$ in $L_\alpha$ only when both magnitudes exceed $a$ on the same half-axis. The Gaussian and crossover use the original energies. This prescription need not preserve weight. Even without a shift, test convergence in the extent and spacing of a sampled mesh.

### A moment test for the logarithmic kernel

For a pure logarithmic line with `accumulation=0`, denote its nonzero energy by $\epsilon$ and set $u=\log|\omega/\epsilon|/\alpha-\alpha/4$. The measure becomes $e^{-u^2}du/\sqrt\pi$ when integrating in increasing magnitude. Completing the square gives, for integer $k\ge0$,

$$
\int \omega^k L_\alpha(\omega,\epsilon)\thinspace d\omega
= \epsilon^k\exp[k(k+1)\alpha^2/4].
$$

The area is unchanged, but at $\alpha=0.4$ the first moment is multiplied by $e^{0.08}\simeq1.08329$. A symmetric pair hides this shift in the total first moment. Test each half-axis separately. In the [crossover example](../examples/nrg-crossover/) the two prescriptions give $1.27511$ and $0.26962$ at the same probe $\omega_0$; the choice of mixing argument can matter more than mesh refinement.

## Adaptive logarithmic widths

For an inelastic line at $e_i$ use the supplied dimensionless sensitivity $s_i=|\partial e_i/\partial z|/|e_i|$ to the twist $z$. The log width is $b_i=\alpha s_i/N_z$. Here `alpha` is a multiplier. Lines with the same energy but different sensitivities must retain their individual widths.

```python
import numpy as np
import zeleno as z

runs = []
for twist, e, s, w, elastic in np.loadtxt("examples/nrg-adaptive/input.dat"):
    bins = [z.AdaptivePole(e, s, w)]
    runs.append(z.AdaptiveRun(twist, 2., .1, 1., "local", False, bins, elastic))
omega = [-.1, 0., .1]
first = z.adaptive_broaden(runs, omega, alpha=1.)
sigma = .3*runs[0].temperature
thermal = z.adaptive_convolve(runs, omega, 1., sigma, z.Convolution.fermi_derivative)
print(first.density[1], first.elastic, thermal[1])
```

The first pass gives zero regular density at zero, plus elastic weight $0.25$. The second gives a finite density $2.91858$ there. With one adaptive HDF5 file per twist use `runs = [z.read_nrg_h5(f"{i}/spec.h5").adaptive for i in (1, 2)]` and check for absent adaptive records before broadening.

For data in memory use `AdaptiveRun(z, Lambda, temperature, bandrescale, name, imaginary, bins, elastic)`. The bins are `AdaptivePole(energy, sensitivity, weight)` objects. The flag `imaginary` records whether the data include an imaginary component. `elastic` is the integrated weight at exactly zero, default zero. The nonzero energies and the elastic weight are separate inputs.

Runs must agree in spectrum name, $\Lambda>1$, positive temperature and band rescaling, and component layout. Twists must be in $(0,1]$ and uniformly spaced modulo one to relative tolerance $10^{-6}$. The allowed sensitivity range is $[0.01,\max(0.01,8\log\Lambda)]$.

Use `run.validate()` on an `AdaptiveRun` when reading or assembling a single twist. It checks metadata, finite weights, compatibility with the real or complex layout and the inelastic energy and sensitivity ranges. Cross-run checks are performed when broadening the ensemble.

`adaptive_broaden` averages over twists. Its `AdaptiveResult` has a regular `density` from $L_{b_i}$ and an `elastic` weight $W_0$ multiplying $\delta(\omega)$. This weight corresponds to `spec.elastic.dat`. The logarithmic kernels are truncated at eight widths on either side of the shifted center in $\log|\omega|$. The omitted fraction of each line is $\mathrm{erfc}(8)$.

## Final convolution

For a width $\sigma=\gamma T>0$, `Convolution.gaussian` (`-f gamma`) and `Convolution.fermi_derivative` (`-x gamma`) use the respective kernels

$$
C_{\mathrm G}(v)=\frac{e^{-v^2/(2\sigma^2)}}{\sqrt{2\pi}\sigma},\qquad
C_{\mathrm F}(v)=\frac{1}{4\sigma\cosh^2[v/(2\sigma)]},\qquad v=\omega-E .
$$

The final Gaussian width is its standard deviation. The primary Gaussian has standard deviation $\omega_0/\sqrt{2}$.

**Fixed-width data.** `nrg_convolve(omega, density, sigma, kernel)` reproduces the discrete final pass on a strictly increasing mesh of at least three points. For interior outputs with $|\omega|<100\sigma$, sum over interior source points $E_j$ with cell widths $(E_{j+1}-E_{j-1})/2$. All other outputs retain their input values. There is no renormalization. Resolve both the line and the kernel on the mesh. If applying both passes, use Gaussian first, then Fermi derivative.

**FDM matrix workflow.** `thermal_convolve(omega, density, sigma)` integrates the linear interpolant against $C_{\mathrm F}$ at every knot, including both endpoints. Outside the table it continues the nearest endpoint value. Apply it to each spectral matrix element before Kramers–Kronig reconstruction. The input may be complex. The same positive weights act on every component. A constant density is preserved even if the kernel is narrower than one panel.

For a panel on either side of the output, let $a$ and $b$ be the nearer and farther distances in units of $\sigma$. With $f(u)=1/(1+e^u)$ the respective nodal weights are

$$
f(a)-\bar f,\qquad \bar f-f(b),\qquad
\bar f=\frac{\log(1+e^{-a})-\log(1+e^{-b})}{b-a}.
$$

These follow by integration by parts. For $b-a<1/16$ Zeleno instead uses four-point Gauss–Legendre quadrature to avoid subtracting nearly equal occupations. Integrating a represented line accurately does not resolve structure missing between the knots.

`diagnose_thermal_mesh(omega, sigma, half_width, max_step_ratio=1)` reports the largest panel width divided by $\sigma$ among panels overlapping the interior of the specified symmetric window. The mesh must cover the window. The reported frequency is the midpoint of the widest panel. A ratio above the limit is inconclusive. This is a mesh check, not an integration error bound.

**Adaptive data.** `adaptive_convolve(runs, omega, alpha, sigma, kernel, refinement=1)` starts from the original runs and returns the final density, including $W_0 C(\omega)$ once. It samples the log pass on a separate mesh with logarithmic step $\min(\log 1.01,\min_i b_i/4)$ divided by the positive integer `refinement`. The mesh extends to $\max|\omega|+(c+1)\sigma$ with $c=8$ for the Gaussian and $38$ for the Fermi derivative. Each interpolated linear segment within $|v|\le c\sigma$ is integrated by four-point Gauss–Legendre quadrature on pieces no wider than $\sigma$. Grids requiring more than four million points per half-axis are rejected.

For a nearly elastic line the two endpoints of a panel can coincide after shifting and scaling by $\sigma$. The quadrature retains the original panel width so the line still contributes its weight. A [numerical warning](diagnostics.md) flags exceptionally small $b_i|e_i|/\sigma$. Check the transition energy before classifying it as elastic.

Use `refinement=2` and compare at fixed output frequencies to estimate the effect of this internal discretization. Refining only the output grid can leave a convolution error unchanged.

### Separating mesh error from a choice of kernel

The [triangular density](../examples/thermal-mesh/) has a cusp exactly on a knot. With $\sigma=0.2$ and step $0.5$, the cell approximation gives $0.80026$ at zero while integrating the represented density gives $0.72543$. Insert the midpoints of all panels with **linearly interpolated** heights. This cannot change the represented curve, so a change of the cell result measures quadrature error alone. Extending the same test to a real spectrum does not test whether an unresolved transition lies between two knots.

For [adaptive data](../examples/nrg-adaptive/) the height of the narrow line falls from $112.835$ to a total of $3.624$ at its energy in the final pass. Before interpreting this change, account for the $0.25$ elastic mass separately: it contributes $2.0833$ at the origin after thermal broadening. A second addition of a broadened elastic peak to the output of `adaptive_convolve` would overcount it.
