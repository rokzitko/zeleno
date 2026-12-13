# Time and frequency

## Imaginary time

At inverse temperature $\beta>0$, `matsubara(n, beta, statistics)` gives the real number $\omega_n$, not $i\omega_n$. The default `Statistics.fermion` means $\omega_n=(2n+1)\pi/\beta$. Choose `Statistics.boson` for $\omega_n=2n\pi/\beta$. Indices can be negative.

For a fermionic spectral measure use `s.imaginary_time(tau, beta, atol=1e-11)`:

$$
G(\tau)=-\int A(E)\frac{e^{-E\tau}}{1+e^{-\beta E}}\thinspace dE,\qquad
0\leq\tau\leq\beta .
$$

The endpoints denote $0^+$ and $\beta^-$. For negative energies the kernel is evaluated with $e^{(\beta-\tau)E}/(1+e^{\beta E})$ to avoid overflow. Discrete and continuous contributions are added. The same quadrature convention applies as for occupation, with extra breakpoints for the decay lengths $1/\tau$ and $1/(\beta-\tau)$ in energy.

For one canonical fermion, $G(0^+)=n-1$, $G(\beta^-)=-n$. In particular the **sum** of the endpoints is $-1$. Do not replace the first point by the last to make a periodic table.

### What can the midpoint tell us about a gap?

At $\tau=\beta/2$ the kernel is even in energy. Rescale the measured value to a density,

$$
\mathcal A_\beta=-\frac{\beta}{\pi}G(\beta/2)
=\int A(E)\frac{\beta}{2\pi\cosh(\beta E/2)}\thinspace dE .
$$

The kernel has unit area on the whole line and width of order $T$. For a fixed continuous density smooth on that scale, $\mathcal A_\beta$ approaches $A(0)$ on cooling. It is not a point measurement. For instance, a pole of weight $W$ at zero adds $\beta W/(2\pi)$, while poles at opposite energies of the same magnitude enter only through the sum of their weights.

Consider the two spectra in the [threshold scan](../examples/gap-test/). With $D=1$ the first is $4\max(|E|-1/2,0)$ and the second is $|E|$ on $[-1,1]$. Both vanish at zero and both have $n=1/2$. For the linear pseudogap, scaling $E$ by temperature gives

$$
\mathcal A_\beta=\frac{4}{\pi\beta}\int_0^{\beta/2}\frac{x}{\cosh x}\thinspace dx
\simeq\frac{2.33249}{\beta}.
$$

For the hard gap only $E\ge1/2$ enters the positive-energy half of the integral. Replacing $1/\cosh(\beta E/2)$ by $2e^{-\beta E/2}$ there and integrating the linear onset gives $\mathcal A_\beta\simeq32e^{-\beta/4}/(\pi\beta)$. Both estimates are low-temperature asymptotes. The exponential involves **half** the distance to the band edge because the propagation time is $\beta/2$.

![Spectral thresholds and the thermal midpoint for two normalized bands.](gap.png)

The left panel shows the exact interpolants and the right panel the scaled midpoint on a logarithmic vertical scale. At $\beta D=8$ the two values are $0.1020$ and $0.2624$; at 32 they are $0.0001065$ and $0.07289$. The figure keeps the spectra fixed as temperature changes. In interacting data the spectrum itself can evolve with $T$; a midpoint trend alone does not determine a zero-temperature gap.

```python
import numpy as np
import zeleno as z

x, hard, soft = np.loadtxt("examples/gap-test/input.dat").T
for beta in (8., 32.):
    for a in (hard, soft):
        g = z.Spectrum(x, a).imaginary_time(beta/2, beta)
        print(beta, -beta*g.real/np.pi)
```

### Commutator spectrum and the zero mode

For a boson use `s.boson_time(tau, beta, static_weight=0, atol=1e-11)` with the commutator density $A$:

$$
G(\tau)=-C-\int A(E)\frac{e^{-E\tau}}{1-e^{-\beta E}}\thinspace dE .
$$

The same method on `MatrixSpectrum` takes an optional matrix $C$. Each band touching or crossing zero must have a knot at zero with exactly zero density. At a band edge a positive onset power suffices even for a nonzero prefactor. The denominator is evaluated with `expm1` near zero. A finite commutator mass at zero is singular and is rejected. Degenerate transitions can have zero commutator weight yet contribute a constant correlation $C$. Supply that correlation **before** the overall minus sign. It adds $-\beta C$ only to the zero Matsubara frequency. It is not inferred from the retarded function.

For arbitrary operator pairs `diagnose_jump(zero_plus, beta_minus, expected, statistics, atol=1e-8)` compares the absolute complex residual of $-G(0^+)-G(\beta^-)$ for fermions or $-G(0^+)+G(\beta^-)$ for bosons to zero after subtracting `expected`. Supply the appropriate anticommutator or commutator, including for off-diagonal elements. A static bosonic contribution cancels. The default statistics are fermionic.

For the coordinate $X=b+b^\dagger$ of an oscillator with $[b,b^\dagger]=1$, the commutator $[X,X]$ vanishes. The lines at $\pm\Omega$ have opposite weights, so use `expected=0` rather than the annihilator's unit jump. The [oscillator calculation](../examples/thermal-edge/) adds a frozen fluctuation $C=0.25$. At $\Omega=0.8$ the zero-frequency retarded value stays at $-2.5$ while the zero Matsubara value changes from $-3$ at $\beta=2$ to $-4.5$ at $\beta=8$. A jump test cannot detect an omitted $C$; check the zero Matsubara value or the nondecaying part of the imaginary-time correlator.

## Sampled functions

Use `RealFrequencyGF(omega, values, statistics=Statistics.fermion, eta=0)` for scalar retarded samples at $\omega+i\eta$. The real, increasing frequency column is relative to the chemical potential. `spectral_density()` makes a linear `Spectrum` from $-\mathrm{Im}\thinspace G/\pi$ for a real spectral measure; any existing broadening stays in the density. A finite table cannot recover unresolved line weights or the missing tails.

`MatsubaraGF(omega, values, beta, statistics, layout, rtol)` checks **real** coordinates with `matsubara_values` and stores a full ordered mesh at the exact theoretical frequencies. The default is fermionic, full mesh, `rtol=1e-10`. `ImaginaryTimeGF(tau, values, beta, statistics)` requires both one-sided endpoints. Both types expose `beta`, `statistics`, `values` and either `omega` or `tau`. Access the same quantities with `()` in C++. `to_tau(tau, moments=[], atol=1e-12)` restores the specified moments, and `to_iw(count)` integrates back at both signs of `count` strictly positive frequencies, including zero once for bosons.

```python
import numpy as np
import zeleno as z

w, r, i = np.loadtxt("examples/iw-roundtrip/input.dat").T
g = z.MatsubaraGF(w,r+1j*i,8,layout=z.MatsubaraLayout.positive_conjugate)
gt = g.to_tau(np.linspace(0,8,513), moments=[1,.5,.25,.125])
print(-gt.values[-1].real, gt.to_iw(64).values[64])
```

In either frequency domain use `bare.dyson(sigma)` or `bare.self_energy(dressed)`. The coordinates and statistics must agree, as must the retarded offsets or inverse temperatures. The new object's `cancellation` vector records one factor per sample; it is empty for ordinary input. The [two-pole calculation](../examples/sampled/) illustrates both domains. The sampled objects are scalar; matrix correlators use the matrix operations, including adjoint rather than elementwise conjugation when applicable.

## Fourier pair

For a complete curve pass a one-dimensional sequence of frequencies to `Spectrum` evaluation or of times to `imaginary_time`, `boson_time`, `iw_to_tau` and `iw_to_tau_moments`. `tau_to_iw` accepts a sequence of integer indices. Each result follows the input order, as a complex NumPy array or C++ vector. Scalar arguments still give a single complex value.

`matsubara_grid(count, beta, statistics=Statistics.fermion, full=False)` returns **complex** arguments $i\omega_n$ for `count` strictly positive frequencies, also including zero for bosons. Set `full=True` to include the negative frequencies in increasing order.

For file input pass the **real** frequency column and complex samples to `matsubara_values(omega, values, beta, statistics=Statistics.fermion, layout=MatsubaraLayout.full, rtol=1e-10)`. It validates each coordinate against the full mesh and returns values in the order required below. The relative tolerance is capped at one quarter of a spacing; the Bose zero must be exact. For nonnegative frequencies only, explicitly choose `MatsubaraLayout.positive_conjugate` **only** if $G(-i\omega)=G(i\omega)^*$ holds for this scalar. The routine reflects the positive samples and includes a real Bose zero mode once. In C++ use `MatsubaraLayout::positive_conjugate`.

The low-level inverse accepts values without coordinates. An even number of positive fermion samples alone looks like a full mesh. Even the endpoint jump will pass when the supplied $M_0$ imposes it. Verify the mesh before discarding its coordinates.

`tau_to_iw(tau, values, n, statistics)` takes a strictly increasing mesh including zero and $\beta$ and computes

$$
G(i\omega_n)=\int_0^\beta e^{i\omega_n\tau}G(\tau)\thinspace d\tau.
$$

Each panel of the linear interpolant is transformed analytically. For a constant panel the transform is proportional to $\sin u/u$ with $u=\omega_n\Delta\tau/2$; the slope contributes its derivative. Near zero a series avoids loss of precision. The integration of the interpolant is exact up to roundoff, but curved data still require mesh refinement. For smooth data halving the mesh spacing usually reduces the leading interpolation error by a factor of four.

`iw_to_tau(values, beta, tau, m0=0, m1=0, statistics=...)` requires a full, ordered sequence of complex values. Use $n=-N,\ldots,N-1$ for fermions and $n=-N,\ldots,N$ for bosons. Positive frequencies alone do not specify a mixed correlator. For a fermionic matrix satisfying the spectral conjugation relation, the missing partner is $G(i\omega_{-n-1})=G(i\omega_n)^\dagger$.

For nonzero frequencies subtract the supplied asymptote $P(z)=M_0/z+M_1/z^2$. The fermionic result is

$$
G(\tau)\simeq\frac{1}{\beta}\sum_{n=-N}^{N-1}
e^{-i\omega_n\tau}[G(i\omega_n)-P(i\omega_n)]
-\frac{M_0}{2}+\frac{M_1}{2}(\tau-\beta/2).
$$

Here and in the bosonic case the approximation is truncation of the residual sum. The two analytic terms include the entire tail. For bosons the corresponding terms are $M_0(s-1/2)-\beta M_1(s^2-s+1/6)/2$ with $s=\tau/\beta$. Include $G(i\omega_0)/\beta$ directly. A static contribution from degenerate states can survive at the bosonic zero frequency even when its commutator spectral weight vanishes.

Increase $N$ to test convergence at fixed moments. A constant high-frequency term, for instance a Hartree shift, has a distributional transform; subtract it separately before applying this routine.

### A check that can fail despite a correct jump

The [half-filled atom](../examples/hubbard-atom/) has $G(-i\omega)=-G(i\omega)$, so after restoring $M_0=1$ its $G(0^+)=-1/2$ is exact for any symmetric cutoff. This is a poor test of the **remaining** tail. Move to a single level at $e=0.75$ with $\beta=8$. For $N=4$ the two-moment endpoint error is $0.001357$ compared with an occupation of $0.002473$. It enters the opposite endpoint with opposite sign, leaving the sum unchanged.

The [convergence calculation](../examples/moment-convergence/) uses exact frequency samples when testing the inverse and exact time samples when testing the forward transform. With a fixed time mesh, adding output frequencies cannot remove the interpolation error; with fixed Matsubara data, a denser output time mesh cannot supply omitted high frequencies. Vary these two cutoffs separately.

### Higher-order subtraction

`iw_to_tau_moments(values, beta, tau, moments, statistics=Statistics.fermion, atol=1e-12)` accepts consecutive complex moments $M_0,\ldots,M_{p-1}$, $p\le17$, in the same full-mesh convention. In C++ include `<zeleno/thermal.hpp>`. It uses the two analytic terms above and adds the omitted pairs of each higher power $M_k/(i\omega)^{k+1}$. Thus higher powers are never evaluated and subtracted at small frequencies.

Write the missing positive frequencies as $\omega=(2\pi/\beta)(a+j)$, with $a=(1+\mathrm{len}(\mathrm{values}))/2$ and $j=0,1,\ldots$. The integral identity

$$
(a+j)^{-k-1}=\frac{1}{k!}\int_0^\infty x^k e^{-(a+j)x}\thinspace dx
$$

turns the sum over $j$ into a geometric series. The negative-frequency partner conjugates the phase and inverse frequency factor, **not** $M_k$. `atol` controls the resulting quadrature, not the omitted asymptotic remainder. Increase the cutoff before adding terms if the first omitted frequency is still on the scale of the spectrum. Inverse-power exterior densities need not have finite higher moments.

## Finite real-time data

`fourier(time, values, omega, origin=0)` integrates a piecewise-linear trace over the supplied time interval, with phase $e^{i\omega(t-\mathrm{origin})}$. It assumes no data outside this interval. A finite observation time produces oscillations on the scale $2\pi/\Delta t_{\mathrm{obs}}$.

For a trace starting at a late time $t_0$, use `origin=t0` to measure the phase from the start of the trace. Zeleno evaluates each midpoint relative to this origin. If you get a [time-mesh warning](diagnostics.md), check the spacing in the original data. Storing $t-t_0$ directly can preserve time differences lost when writing large absolute times.

For retarded data on a common mesh $t_0,\ldots,t_{N-1}$, `TwoTime(times, columns)` accepts $N$ columns. Column $j$ contains $G^R(t_i,t_j)$ for $i=j,\ldots,N-1$, starting with the right limit. `g(i,j)` is zero before the perturbation. `g.transform(j, omega)` fixes **the earlier time** and integrates over relative time $s=t_i-t_j$ up to the last observed point. The final column has no time interval and cannot be transformed. Different columns have different observation times. Use a common cutoff when comparing resolution.

## Quenches and complex residues

For evolution after a sudden quench use `Quench(terms)` with `Transition(energy, omega, weight)` for each excitation energy $x$, coherence frequency $\Omega$ and complex amplitude $W$. For $t_1\ge t_2\ge 0$ the two equivalent representations are

$$
G^R(t_1,t_2)=-i\sum_j W_j e^{-i\Omega_j t_2} e^{-ix_j(t_1-t_2)},\qquad
G^R(z,t_2)=\sum_j \frac{W_j e^{-i\Omega_j t_2}}{z-x_j}.
$$

`q.retarded(t1,t2)` evaluates the first expression, returning zero for $t_1<t_2$. `q.at(t2)(z)` evaluates the second. This convention differs from a Wigner transform at fixed center time. `q.time_average()` retains precisely the terms with $\Omega=0$, including degenerate coherences. This is a time average, not necessarily a thermal state.

The distinction changes frequencies, not just amplitudes. For one term, at fixed center $T$ the earlier time is $t_2=T-s/2$, so

$$
e^{-i\Omega t_2}e^{-ixs}=e^{-i\Omega T}e^{-i(x-\Omega/2)s}.
$$

The same coherence oscillates in relative time at $x$ for a fixed earlier time and at $x-\Omega/2$ for a fixed center. For the [dimer transition](../examples/quench/) with $x=3,\Omega=-2$ these frequencies are 3 and 4. In addition, the post-quench center-time trace stops at $s=2T$ even if arbitrarily late measurements are available. A comparison of the two spectra must specify both the time convention and the lag interval.

Write $R=W e^{-i\Omega t_2}$. The contribution to $-\mathrm{Im}\thinspace G^R/\pi$ is

$$
\mathrm{Re}\thinspace R\thinspace\delta(\omega-x)
-\frac{\mathrm{Im}\thinspace R}{\pi}\mathrm{PV}\frac{1}{\omega-x}.
$$

A plot of the broadened real weights alone misses the second term. For a Lorentzian plot evaluate `-q.at(t)(w+1j*eta).imag/np.pi` directly. Do not apply a thermal occupation formula to this fixed-time function.

![Spectral function after a quench in a two-site system.](quench.png)

Two spinless sites, hopping $J$, interaction $4J$, initially one particle on site 1. Both curves have total weight one. The orange region at $t=\pi/(4J)$ has negative spectral weight despite exact retarded evolution. The figure uses $\eta=0.1J$. The worked example gives the unbroadened result at zero frequency.

For the earlier-time convention in time-dependent NRG see H. T. M. Nghiem and T. A. Costi, [Phys. Rev. B **101**, 075118 (2020)](https://doi.org/10.1103/PhysRevB.101.075118).

## Lesser, greater and Keldysh components

Set $\eta=+1$ for fermions and $\eta=-1$ for bosons. For an annihilation operator $d$ the conventions are

$$
G^<(t_1,t_2)=i\eta\langle d^\dagger(t_2)d(t_1)\rangle,\qquad
G^>(t_1,t_2)=-i\langle d(t_1)d^\dagger(t_2)\rangle .
$$

`Keldysh(times, lesser, greater, statistics=Statistics.fermion)` accepts two full square arrays on one strictly increasing mesh, with **row** $i$ for $t_1=t_i$ and **column** $j$ for $t_2=t_j$. Each entry is complex. Store both triangles, also for mixed correlators; no conjugation symmetry is imposed. In C++ include `<zeleno/wigner.hpp>`.

Use `data(component, i, j)` with `Component.lesser`, `greater`, `keldysh`, `retarded` or `advanced`. With $s=t_1-t_2$ and $D=G^>-G^<$,

$$
G^K=G^>+G^<,\qquad G^R=\theta(s)D,\qquad G^A=-\theta(-s)D .
$$

The stored diagonal of $G^R$ is its right limit and that of $G^A$ its left limit. Thus $G^R-G^A=D$ off the diagonal; do not subtract the two one-sided limits at the same sample to get the equal-time jump. For one canonical orbital, $iD(t,t)=1$ and `data.occupation(i)` gives $n(t_i)=-i\eta G^<(t_i,t_i)$. A retarded function alone does not determine the occupation after a quench.

`diagnose_equal_time(data, i, atol=1e-8, measured_occupation=None)` checks the canonical anticommutator or commutator, the reality of the occupation, its lower bound zero and, for fermions, its upper bound one. Supply an independent measurement to check the occupation itself. These diagonal checks do not apply to a general operator pair.

## Wigner transforms at fixed center time

For times observed on $[t_0,t_f]$, choose a center $t_0<T<t_f$. The available relative times satisfy $|s|\le L=2\min(T-t_0,t_f-T)$. For any component $X$ the finite-window Wigner transform is

$$
G^X(T,\omega)=\int_{-L}^L e^{i\omega s}W(s)
G^X(T+s/2,T-s/2)\thinspace ds .
$$

Only $s\ge0$ contributes for the retarded function, only $s\le0$ for the advanced function. For a `Keldysh` table use `data.wigner_trace(component, center)`. For a retarded `TwoTime` triangle use `data.wigner_trace(center)`. Both return `RelativeTime` with `lag`, `values` and `max_lag`. The original `TwoTime.transform` fixes $t_2$, so the two transforms generally differ even at equal observation length.

For the [interacting dimer](../examples/wigner/) above, compare two windows of **equal length**. The first array index labels $t_1$, the second $t_2$. The greater component acquires the phase of the doubly occupied state, whereas the lesser one propagates the vacuum.

```python
import numpy as np
import zeleno as z

t = np.linspace(0., 1.5, 129)
x, y = t[:, None], t[None, :]
lesser = 1j*np.cos(x)*np.cos(y)
greater = -1j*np.exp(-4j*(x-y))*np.sin(x)*np.sin(y)
data = z.Keldysh(t, lesser, greater)
trace = data.wigner_trace(z.Component.retarded, center=.75)
shorter = trace.truncated(1.)
g_box = shorter.transform(.37)
g_hann = shorter.transform(.37, z.TimeWindow.hann)
print(g_box, g_hann)
```

The rectangular result is $-0.14163-0.44447i$; the Hann result is $-0.11216-0.34362i$. This change occurs on the same trajectory, at the same center, with the same lag cutoff. It measures sensitivity to the weight assigned to late lags.

The center need not be a knot. Each mesh rectangle is split along its increasing diagonal. Zeleno linearly interpolates on each triangle and intersects the resulting surface with $t_1+t_2=2T$. This keeps the causal boundary on a mesh edge. For stationary data on a uniform grid it gives linear interpolation in $s$. For nonstationary data it also interpolates in center time; refine the original time mesh to check this error.

`RelativeTime(lag, values)` can also be supplied directly, with an explicit knot at zero and a one-sided or symmetric interval. `truncated(cutoff)` inserts interpolated endpoints as needed. The default `TimeWindow.rectangular` uses $W=1$. `TimeWindow.hann` uses $W=(1+\cos(\pi s/L))/2$ with the current maximum lag $L$. It evaluates three rectangular transforms at $\omega,\omega\pm\pi/L$ with weights $1/2,1/4,1/4$. Thus the taper acts on the entire interpolant, without rescaling its amplitude.

`diagnose_window(trace, omega, shorter, atol, window=TimeWindow.rectangular, target_spacing=None)` compares the supplied trace and a shorter one using the same window type. It reports the largest absolute complex change and its frequency, with `inconclusive` for a drift exceeding `atol`. The second finding gives `box_spacing`, $2\pi$ divided by the full lag span ($L$ for a causal trace, $2L$ for a symmetric trace). It is inconclusive unless a supplied upper limit is met. This nominal rectangular scale is not a bound on resolvable peak separations. A taper reduces sidelobes at the cost of a wider main peak. Compare different centers at a common cutoff.

## Equilibrium fluctuation–dissipation check

`diagnose_fdt(omega, retarded, lesser, greater, temperature, statistics=Statistics.fermion, atol=1e-8)` takes **stationary frequency-domain** samples for one diagonal element at positive temperature $T_{\mathrm{bath}}$. Frequencies are relative to the chemical potential. It checks $G^>-G^<=D_R=2i\thinspace\mathrm{Im}\thinspace G^R$, $\mathrm{Re}\thinspace G^K=0$, and, with $u=\tanh[\omega/(2T_{\mathrm{bath}})]$,

$$
G^K=uD_R\quad\text{(fermions)},\qquad D_R=uG^K\quad\text{(bosons)} .
$$

The inverse bosonic relation avoids dividing by zero. At zero frequency it tests only $D_R=0$ and cannot determine a static fluctuation. Each finding reports the largest absolute residual and its frequency. Use a common normalization, including any $2\pi$ factors. Time truncation convolves the spectra in frequency and does not commute with the thermal factor. Even equilibrium data can therefore fail this test after windowing. It is not a causality test for a transient state.

The [shifted resonance](../examples/fluctuation/) gives a diagnostic sequence: first check $G^>-G^<$ against $D_R$, then test the thermal factor. Shifting the occupation function by $0.25$ at temperature $0.25$ leaves the first check intact but produces a maximum thermal residual of $0.9242$ for the unit-width level. Shifting the energy reference used in the test restores agreement. A relative normalization error between the retarded and lesser/greater data can already break the first check.

### A bosonic test at zero frequency

For a critically damped oscillator in units of its natural frequency take $G^R=1/(\omega+i)^2$. Its spectral density is odd and positive for $\omega>0$. Then

$$
D_R=\frac{-4i\omega}{(1+\omega^2)^2},\qquad
G^K(\omega)=\frac{D_R}{\tanh(\omega/2T)},\qquad
\lim_{\omega\to0}G^K(\omega)=-8iT .
$$

Use the limit for the regular sample at zero. Construct the two components by solving for their sum and difference:

```python
import numpy as np
import zeleno as z

w = np.linspace(-2., 2., 9)
t = .25
g = 1/(w+1j)**2
d = 2j*g.imag
k = np.full_like(d, -8j*t)
nz = w != 0
k[nz] = d[nz]/np.tanh(w[nz]/(2*t))
for zero in (-8j*t, 0j):
    k[~nz] = zero
    report = z.diagnose_fdt(w, g, (k-d)/2, (k+d)/2, t, z.Statistics.boson)
    print(zero, [r.value for r in report])
```

Both sets of residuals vanish up to rounding. Only the first value, $-2i$, agrees with the continuous limit. The second sample passes because the thermal factor multiplying it is zero. A static delta function is a third possibility: its integrated weight is not a finite value of $G^K(0)$. In imaginary time the corresponding constant correlation must be specified separately.
