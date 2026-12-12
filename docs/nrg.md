# Broadening NRG spectra

The numerical renormalization group (NRG) produces a discrete set of transitions. Before smoothing, check the signed sum of the **integrated** weights. Broadening changes line shapes and generally changes higher moments. In particular a finite value of $A(0)$ after smoothing need not imply a continuum of low-energy states.

The routines below use the conventions of NRG Ljubljana's `broaden` tool. Include `<zeleno/nrg.hpp>` in C++ or `import zeleno as z` in Python. Use one energy unit for frequencies, temperatures and linear widths. The mesh contains the frequencies at which the density is requested. There is no implicit spin sum, band rescaling or normalization.

## Twist averaging

`z_average(runs)` accepts one list of `Pole` objects per twist of the logarithmic discretization. It combines exactly coincident energies and divides the total weight at each energy by the number $N_z$ of runs. Empty lists count. The output is a list of poles sorted by increasing energy. Real, signed and complex weights are supported. For example, with one native binary file per twist:

```python
import numpy as np
import zeleno as z

paths = ["1/spec.bin", "2/spec.bin"]
poles = z.z_average([z.read_bins(path).poles for path in paths])
print(z.Spectrum(poles=poles).moment(0))
omega = np.linspace(-1., 1., 2001)
a = z.nrg_broaden(poles, omega, alpha=.4, omega0=.1, crossover=z.Crossover.peak)
```

Binary bins have no twist metadata. Check that the input files represent distinct twists of the same calculation with equal statistical weight. Do not mix individual runs and averages of several runs.

### Streaming native bins

For one large binary file, `nrg_broaden_file(path, omega, alpha, omega0, crossover, accumulation=0, complex_weights=False, chunk_size=16384, workers=1)` applies the fixed kernel below without constructing a `Pole` list for the entire file. Pass a path string. A record is two native doubles (energy and weight), or three (energy, real and imaginary parts of the weight) with `complex_weights=True`. A partial or nonfinite record raises an exception. An empty file contributes zero.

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

## Adaptive logarithmic widths

For an inelastic line at $e_i$ use the supplied dimensionless sensitivity $s_i=|\partial e_i/\partial z|/|e_i|$ to the twist $z$. The log width is $b_i=\alpha s_i/N_z$. Here `alpha` is a multiplier. Lines with the same energy but different sensitivities must retain their individual widths.

```python
import zeleno as z

records = [z.read_nrg_h5(f"{i}/spec.h5") for i in (1, 2)]
runs = [record.adaptive for record in records]
omega = [-.1, 0., .1]
first = z.adaptive_broaden(runs, omega, alpha=1.)
print(first.density, first.elastic)
sigma = .3*runs[0].temperature
thermal = z.adaptive_convolve(runs, omega, 1., sigma, z.Convolution.fermi_derivative)
```

For data in memory use `AdaptiveRun(z, Lambda, temperature, bandrescale, name, imaginary, bins, elastic)`. The bins are `AdaptivePole(energy, sensitivity, weight)` objects. The flag `imaginary` records whether the data include an imaginary component. `elastic` is the integrated weight at exactly zero, default zero. The nonzero energies and the elastic weight are separate inputs.

Runs must agree in spectrum name, $\Lambda>1$, positive temperature and band rescaling, and component layout. Twists must be in $(0,1]$ and uniformly spaced modulo one to relative tolerance $10^{-6}$. The allowed sensitivity range is $[0.01,\max(0.01,8\log\Lambda)]$.

`adaptive_broaden` averages over twists. Its result has a regular `density` from $L_{b_i}$ and an `elastic` weight $W_0$ multiplying $\delta(\omega)$. This weight corresponds to `spec.elastic.dat`. The logarithmic kernels are truncated at eight widths on either side of the shifted center in $\log|\omega|$. The omitted fraction of each line is $\mathrm{erfc}(8)$.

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

Use `refinement=2` and compare at fixed output frequencies to estimate the effect of this internal discretization. Refining only the output grid can leave a convolution error unchanged.
