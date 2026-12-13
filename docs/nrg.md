# Broadening of NRG spectra

The numerical renormalization group (NRG) yields a discrete set of transitions with integrated spectral weights. Their signed sum gives the zeroth moment before broadening. Even a normalized broadening kernel generally changes higher moments and redistributes spectral weight near the Fermi level. In particular, a finite broadened density $A(0)$ does not establish the presence of a low-energy continuum.

The conventions are those of NRG Ljubljana's `broaden` program. Frequencies, temperatures and linear widths are expressed in the same energy unit. The output mesh specifies the frequencies at which the density is evaluated. Spin summation, band rescaling and normalization are explicit choices of the calculation. The C++ header is `<zeleno/nrg.hpp>`; the Python examples use `import zeleno as z`.

## Effect of broadening on integrated observables

For a canonical fermion, the three sums $\sum_j w_j$, $\sum_j e_jw_j$ and $\sum_j w_j f(e_j,T)$ over unbroadened transitions test spectral completeness, the energy origin and the filling, respectively. Broadening replaces the contribution of each transition by an integral over its line shape. For an observable with kernel $F$,

$$
O_{\rm smooth}-O_{\rm lines}
=\sum_j w_j\left[\int K(\omega,e_j) F(\omega)\thinspace d\omega-F(e_j)\right].
$$

Even a unit-area kernel need not preserve the occupation. For example, at zero temperature a positive-energy line contributes nothing before broadening. A Gaussian of width $b$ transfers a fraction $\mathrm{erfc}(e/b)/2$ below zero, about $0.07865$ at $e=b$. A logarithmic kernel restricted to its own half-axis gives zero in this test. At finite temperature even that restriction does not preserve the Fermi integral.

The [three native records](../examples/nrg-files/) give unit weight and first moment $-0.25$ in either representation. At $T=0$ the occupation is $0.50+0.25/2=0.625$. Assigning the zero mode to a bin at a small positive energy instead gives zero occupation of this mode in the strict zero-temperature limit. The difference becomes small for temperatures much larger than the bin energy. The elastic weight stored separately in the adaptive representation resolves this ambiguity.

## Twist averaging

`z_average(runs)` accepts one list of `Pole` objects per twist of the logarithmic discretization. At each distinct energy the sum of the coincident residues is divided by the number $N_z$ of runs, including runs with empty lists. The poles are returned in increasing order of energy. The weights may be real, signed or complex. The [crossover example](../examples/nrg-crossover/) groups the transitions by run index:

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

The integrated weight is unity and the density at zero is approximately $2.03684$. Only one run has a transition at $0.05$, so its weight decreases from $0.3$ to $0.15$ on averaging. For native files the corresponding input is `runs = [z.read_bins(f"{i}/spec.bin").poles for i in (1, 2)]`. The binary files contain no twist metadata. Equal weighting presumes distinct twists of the same calculation; including both individual runs and their average would generally count some twists more than once.

### Sequential integration of native binary records

For a large binary file `nrg_broaden_file` applies the fixed kernel below without storing the entire list of poles. The following calculation uses the three records of the [file example](../examples/nrg-files/) and shows the default values of the optional arguments:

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

The input is a path string. A record consists of two native doubles (energy and weight), or three (energy, real and imaginary parts of the weight) for `complex_weights=True`. A partial or nonfinite record raises an exception. An empty file contributes zero.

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

The positive crossover energy $\omega_0$ is an explicit input. In the `broaden` program a final positional argument `omega0_ratio` equal to $r$ corresponds to $\omega_0=rT$. Omitting it gives $10^{-9}T$. Two prescriptions for the argument of the mixing function are available:

- `Crossover.peak` (`-n`) uses $x=e$. Since the mixing fraction is constant during integration over $\omega$, the two unit-area kernels conserve the weight of each line on the full axis. An exact zero mode becomes a pure Gaussian.
- `Crossover.output` (the tool's default) uses $x=\omega$. The integral can differ from one. For example, a unit line at zero with $\alpha=0.4$ retains weight $0.67932335$ for any positive $\omega_0$.

For `accumulation` equal to $a>0$ (`-a`), the logarithmic accumulation points move to $\pm a$. A line with $|e|>a$ is broadened in the shifted coordinates: on its own half-axis $L_\alpha(\omega,e)$ becomes $L_\alpha(|\omega|-a,|e|-a)$ for $|\omega|>a$ and vanishes for $|\omega|\le a$. A line with $|e|\le a$ retains the unshifted $L_\alpha$. The Gaussian and crossover function use the original energies. Each logarithmic term therefore keeps unit area, and `Crossover.peak` conserves the weight of every line also for $a>0$. A BCS density binned on the shifted mesh with $a=\Delta$ thus remains zero inside the gap. NRG Ljubljana's `broaden` up to version 2026.09 applied the unshifted kernel at $|\omega|\le a$ also to lines with $|e|>a$. Its default mesh for `-a` contains no frequencies inside the gap, but a custom mesh (`-L`) or an arbitrary `omega` here would show this spurious weight: about $0.45$ inside the gap for a line just above $a$ and $0.3\le\alpha\le0.5$, with a jump of the density at $|\omega|=a$. Independently of the kernel, the numerical integral of a sampled spectrum depends on the mesh spacing and energy cutoff.

### A moment test for the logarithmic kernel

For a pure logarithmic line with `accumulation=0`, denote its nonzero energy by $\epsilon$ and set $u=\log|\omega/\epsilon|/\alpha-\alpha/4$. The measure becomes $e^{-u^2}du/\sqrt\pi$ when integrating in increasing magnitude. Completing the square gives, for integer $k\ge0$,

$$
\int \omega^k L_\alpha(\omega,\epsilon)\thinspace d\omega
= \epsilon^k\exp[k(k+1)\alpha^2/4].
$$

The area is unchanged, whereas at $\alpha=0.4$ the first moment is multiplied by $e^{0.08}\simeq1.08329$. For a symmetric pair this change cancels in the total first moment and is visible only in the separate half-axis contributions. In the [crossover example](../examples/nrg-crossover/) the two prescriptions give $1.27511$ and $0.26962$ at the same frequency $\omega_0$. This difference persists under mesh refinement.

## Adaptive logarithmic widths

For an inelastic transition at $e_i$ the dimensionless sensitivity to the twist $z$ is $s_i=|\partial e_i/\partial z|/|e_i|$. The logarithmic width is $b_i=\alpha s_i/N_z$, where `alpha` is a common multiplier. Transitions at the same energy but with different sensitivities retain their individual widths.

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

The first step gives zero regular density at the origin and a separate elastic weight of $0.25$. The second gives a finite density of $2.91858$ there. For one adaptive HDF5 file per twist the input is `runs = [z.read_nrg_h5(f"{i}/spec.h5").adaptive for i in (1, 2)]`, provided that each file contains adaptive records.

![Transition-dependent logarithmic widths and convolution with the negative Fermi derivative. The dashed curve gives the contribution of the elastic line alone.](figures/nrg-adaptive.png)

The data for one twist are represented by `AdaptiveRun(z, Lambda, temperature, bandrescale, name, imaginary, bins, elastic)`. The bins are `AdaptivePole(energy, sensitivity, weight)` objects for nonzero transition energies. The flag `imaginary` records whether the data include an imaginary component. The separate argument `elastic` gives the integrated weight at exactly zero and defaults to zero.

Runs must agree in spectrum name, $\Lambda>1$, positive temperature and band rescaling, and component layout. Twists must be in $(0,1]$ and uniformly spaced modulo one to relative tolerance $10^{-6}$. The allowed sensitivity range is $[0.01,\max(0.01,8\log\Lambda)]$.

For a single twist, `run.validate()` checks the metadata, finiteness of the weights, compatibility with the real or complex layout and the ranges of inelastic energies and sensitivities. The consistency of the different runs is checked when broadening the ensemble.

`adaptive_broaden` averages over twists. Its `AdaptiveResult` has a regular `density` from $L_{b_i}$ and an `elastic` weight $W_0$ multiplying $\delta(\omega)$. This weight corresponds to `spec.elastic.dat`. The logarithmic kernels are truncated at eight widths on either side of the shifted center in $\log|\omega|$. The omitted fraction of each line is $\mathrm{erfc}(8)$.

## Final convolution

For a width $\sigma=\gamma T>0$, `Convolution.gaussian` (`-f gamma`) and `Convolution.fermi_derivative` (`-x gamma`) use the respective kernels

$$
C_{\mathrm G}(v)=\frac{e^{-v^2/(2\sigma^2)}}{\sqrt{2\pi}\sigma},\qquad
C_{\mathrm F}(v)=\frac{1}{4\sigma\cosh^2[v/(2\sigma)]},\qquad v=\omega-E .
$$

The final Gaussian width is its standard deviation. The primary Gaussian has standard deviation $\omega_0/\sqrt{2}$.

**Fixed-width data.** `nrg_convolve(omega, density, sigma, kernel)` reproduces the discrete final convolution on a strictly increasing mesh of at least three points. For interior frequencies with $|\omega|<100\sigma$, the sum runs over interior source points $E_j$ with cell widths $(E_{j+1}-E_{j-1})/2$. All other outputs retain their input values. There is no renormalization. The mesh must resolve both the line and the kernel. If both convolutions are applied, the Gaussian precedes the Fermi derivative.

**Full-density-matrix NRG.** `thermal_convolve(omega, density, sigma)` integrates the linear interpolant against $C_{\mathrm F}$ at every knot, including both endpoints. Outside the table the density is continued with the nearest endpoint value. The convolution acts on each spectral matrix element before Kramers–Kronig reconstruction. The input may be complex. The same positive weights act on every component. A constant density is preserved even if the kernel is narrower than one mesh interval.

For a panel on either side of the output, let $a$ and $b$ be the nearer and farther distances in units of $\sigma$. With $f(u)=1/(1+e^u)$ the respective nodal weights are

$$
f(a)-\bar f,\qquad \bar f-f(b),\qquad
\bar f=\frac{\log(1+e^{-a})-\log(1+e^{-b})}{b-a}.
$$

These follow by integration by parts. For $b-a<1/16$ Zeleno instead uses four-point Gauss–Legendre quadrature to avoid subtracting nearly equal occupations. Integrating a represented line accurately does not resolve structure missing between the knots.

`diagnose_thermal_mesh(omega, sigma, half_width, max_step_ratio=1)` reports the largest panel width divided by $\sigma$ among panels overlapping the interior of the specified symmetric window. The mesh must cover the window. The reported frequency is the midpoint of the widest panel. A ratio above the limit is inconclusive. This is a mesh check, not an integration error bound.

**Adaptive data.** `adaptive_convolve(runs, omega, alpha, sigma, kernel, refinement=1)` starts from the original runs and returns the final density, including $W_0 C(\omega)$ once. It evaluates the logarithmically broadened spectrum on a separate mesh with logarithmic step $\min(\log 1.01,\min_i b_i/4)$ divided by the positive integer `refinement`. The mesh extends to $\max|\omega|+(c+1)\sigma$ with $c=8$ for the Gaussian and $38$ for the Fermi derivative. Each interpolated linear segment within $|v|\le c\sigma$ is integrated by four-point Gauss–Legendre quadrature on pieces no wider than $\sigma$. Grids requiring more than four million points per half-axis are rejected.

For a nearly elastic line the two endpoints of a panel can coincide after shifting and scaling by $\sigma$. The quadrature retains the original panel width so the line still contributes its weight. A [numerical warning](diagnostics.md) flags exceptionally small $b_i|e_i|/\sigma$. The distinction between an elastic contribution and a narrow inelastic line then depends on the precision of the transition energy.

A comparison with `refinement=2` at fixed output frequencies measures the effect of this internal discretization. Refining only the output mesh can leave the convolution error unchanged.

### Quadrature error at fixed spectral density

The [triangular density](../examples/thermal-mesh/) has a cusp at a mesh point. With $\sigma=0.2$ and step $0.5$, the cell approximation gives $0.80026$ at zero, whereas integration of the interpolant gives $0.72543$. Insertion of the linearly interpolated midpoints leaves the represented density invariant. Any resulting change in the cell sum is therefore due to quadrature alone. This comparison is insensitive to unresolved transitions between the original knots.

In the [adaptive example](../examples/nrg-adaptive/) the density at the narrow transition decreases from $112.835$ to $3.624$ after thermal convolution. The elastic weight of $0.25$ contributes $2.0833$ at the origin. This contribution is already included in the output of `adaptive_convolve`.
