# Time and frequency

## Imaginary time

At inverse temperature $\beta>0$ the Matsubara frequencies are $\omega_n=(2n+1)\pi/\beta$ for fermions and $\omega_n=2n\pi/\beta$ for bosons, with integer $n$ of either sign. `matsubara(n, beta, statistics)` returns the real frequency $\omega_n$. The default is `Statistics.fermion`; `Statistics.boson` selects the bosonic mesh.

For a fermionic spectral measure, `s.imaginary_time(tau, beta, atol=1e-11)` evaluates

$$
G(\tau)=-\int A(E)\frac{e^{-E\tau}}{1+e^{-\beta E}}\thinspace dE,\qquad
0\leq\tau\leq\beta .
$$

The endpoints denote $0^+$ and $\beta^-$. For negative energies the kernel is evaluated with $e^{(\beta-\tau)E}/(1+e^{\beta E})$ to avoid overflow. Discrete and continuous contributions are added. The same quadrature convention applies as for occupation, with extra breakpoints for the decay lengths $1/\tau$ and $1/(\beta-\tau)$ in energy.

For a canonical fermion, $G(0^+)=n-1$ and $G(\beta^-)=-n$. The sum of the two endpoint values is $-1$, a consequence of the equal-time anticommutator. Identifying the endpoints would remove the information on this discontinuity.

### Low-temperature behavior of the midpoint

At $\tau=\beta/2$ the kernel is even in energy. A convenient quantity with the dimensions of a density of states is

$$
\mathcal A_\beta=-\frac{\beta}{\pi}G(\beta/2)
=\int A(E)\frac{\beta}{2\pi\cosh(\beta E/2)}\thinspace dE .
$$

The kernel has unit integral on the real axis and width of order $T$. For a temperature-independent density continuous at zero, $\mathcal A_\beta$ tends to $A(0)$ as $T\to0$. At finite temperature it is a thermal average. A pole of weight $W$ at zero adds $\beta W/(2\pi)$, whereas two poles at opposite energies of equal magnitude enter only through the sum of their weights. A logarithmic divergence of the DOS produces logarithmic growth of $\mathcal A_\beta$, distinct from the $1/T$ contribution of a flat band.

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

For a bosonic commutator density $A$, `s.boson_time(tau, beta, static_weight=0, atol=1e-11)` evaluates

$$
G(\tau)=-C-\int A(E)\frac{e^{-E\tau}}{1-e^{-\beta E}}\thinspace dE .
$$

A degenerate transition can have vanishing commutator weight yet contribute a constant correlation $C$. Its contribution is $-C$ in imaginary time and $-\beta C$ at zero Matsubara frequency only. The retarded function does not determine $C$. The argument `static_weight` specifies $C$ before the overall minus sign and is a matrix for `MatrixSpectrum`.

A band touching or crossing zero requires a knot there with exactly vanishing density. At an edge a positive effective onset exponent suffices even for a nonzero prefactor. The denominator is evaluated with `expm1` near zero. A nonzero commutator weight at zero energy would make the integral singular and is rejected.

For arbitrary operator pairs `diagnose_jump(zero_plus, beta_minus, expected, statistics, atol=1e-8)` tests the difference between the calculated jump and `expected` in absolute value. The combination $-G(0^+)-G(\beta^-)$ for fermions gives the anticommutator expectation value; $-G(0^+)+G(\beta^-)$ for bosons gives the commutator expectation value. The appropriate matrix element is required also for off-diagonal correlators. A static bosonic term cancels. The default statistics are fermionic.

For the oscillator coordinate $X=b+b^\dagger$ with $[b,b^\dagger]=1$, the commutator $[X,X]$ vanishes. The opposite weights at $\pm\Omega$ imply `expected=0`, in contrast to the unit jump for the annihilation operator. In the [oscillator calculation](../examples/thermal-edge/) a static fluctuation $C=0.25$ is added. At $\Omega=0.8$ the zero-frequency retarded value remains $-2.5$ while the zero Matsubara value changes from $-3$ at $\beta=2$ to $-4.5$ at $\beta=8$. An omitted $C$ is detectable in the zero Matsubara component or the nondecaying part of the imaginary-time correlator, but not in the jump.

## Sampled functions

`RealFrequencyGF(omega, values, statistics=Statistics.fermion, eta=0)` represents scalar retarded samples at $\omega+i\eta$. The real frequencies increase monotonically and are measured from the chemical potential. For a real spectral measure, `spectral_density()` constructs a `Spectrum` by linear interpolation of $-\mathrm{Im}\thinspace G/\pi$. Any broadening already present in the samples remains in this density. A finite table cannot recover unresolved line weights or missing tails.

`MatsubaraGF(omega, values, beta, statistics, layout, rtol)` checks **real** coordinates with `matsubara_values` and stores a full ordered mesh at the exact theoretical frequencies. The defaults are fermionic statistics, the full mesh and `rtol=1e-10`. `ImaginaryTimeGF(tau, values, beta, statistics)` requires both one-sided endpoints. Both types have properties `beta`, `statistics`, `values` and either `omega` or `tau`, with corresponding accessor functions in C++. The transform `to_tau(tau, moments=[], atol=1e-12)` restores the specified moments. The reverse transform `to_iw(count)` gives `count` pairs of opposite frequencies and, for bosons, one zero mode.

```python
import numpy as np
import zeleno as z

w, r, i = np.loadtxt("examples/iw-roundtrip/input.dat").T
g = z.MatsubaraGF(w,r+1j*i,8,layout=z.MatsubaraLayout.positive_conjugate)
gt = g.to_tau(np.linspace(0,8,513), moments=[1,.5,.25,.125])
print(-gt.values[-1].real, gt.to_iw(64).values[64])
```

In either frequency domain, `bare.dyson(sigma)` determines the interacting propagator and `bare.self_energy(dressed)` extracts the self-energy. The coordinates and statistics must agree, as must the retarded offsets or inverse temperatures. The result contains one `cancellation` factor per sample; the corresponding vector is empty for the input data. The [two-pole calculation](../examples/sampled/) illustrates both domains. These sampled functions are scalar. For matrix correlators the conjugation relation involves the adjoint, rather than elementwise complex conjugation.

## Fourier transformation between imaginary time and Matsubara frequency

`Spectrum` accepts a one-dimensional sequence of frequencies. Similarly, `imaginary_time`, `boson_time`, `iw_to_tau` and `iw_to_tau_moments` accept a sequence of times, and `tau_to_iw` a sequence of integer indices. The result is a complex NumPy array or C++ vector in the input order. A scalar argument gives a single complex value.

`matsubara_grid(count, beta, statistics=Statistics.fermion, full=False)` returns **complex** arguments $i\omega_n$ for `count` strictly positive frequencies, also including zero for bosons. The option `full=True` prepends the negative frequencies in increasing order.

For tabulated data `matsubara_values(omega, values, beta, statistics=Statistics.fermion, layout=MatsubaraLayout.full, rtol=1e-10)` checks the real frequency column against the theoretical mesh and returns the complex values in the required order. The relative tolerance is capped at one quarter of a spacing; the bosonic zero must be exact. For nonnegative frequencies the layout `MatsubaraLayout.positive_conjugate` assumes the scalar symmetry $G(-i\omega)=G(i\omega)^*$. The negative frequencies are then obtained by reflection and the real bosonic zero mode is included once. The C++ name is `MatsubaraLayout::positive_conjugate`.

The inverse transform itself receives no coordinates. An even number of positive fermionic frequencies is indistinguishable by length from a complete mesh. The endpoint jump is also insensitive to such an error if it is imposed by the supplied $M_0$. This ambiguity motivates the coordinate check before transformation.

`tau_to_iw(tau, values, n, statistics)` takes a strictly increasing mesh including zero and $\beta$ and computes

$$
G(i\omega_n)=\int_0^\beta e^{i\omega_n\tau}G(\tau)\thinspace d\tau.
$$

Each panel of the linear interpolant is transformed analytically. For a constant panel the transform is proportional to $\sin u/u$ with $u=\omega_n\Delta\tau/2$; the slope contributes its derivative. Near zero a series avoids loss of precision. The integration of the interpolant is exact up to roundoff, but curved data still require mesh refinement. For smooth data halving the mesh spacing usually reduces the leading interpolation error by a factor of four.

`iw_to_tau(values, beta, tau, m0=0, m1=0, statistics=...)` requires a full, ordered sequence of complex values. The index ranges are $n=-N,\ldots,N-1$ for fermions and $n=-N,\ldots,N$ for bosons. Positive frequencies alone do not specify a mixed correlator. For a fermionic matrix satisfying the spectral conjugation relation, the missing partner is $G(i\omega_{-n-1})=G(i\omega_n)^\dagger$.

After subtraction of the specified asymptote $P(z)=M_0/z+M_1/z^2$ at nonzero frequencies, the fermionic result is

$$
G(\tau)\simeq\frac{1}{\beta}\sum_{n=-N}^{N-1}
e^{-i\omega_n\tau}[G(i\omega_n)-P(i\omega_n)]
-\frac{M_0}{2}+\frac{M_1}{2}(\tau-\beta/2).
$$

Here and in the bosonic case the approximation is truncation of the residual sum. The two analytic terms include the entire tail. For bosons the corresponding terms are $M_0(s-1/2)-\beta M_1(s^2-s+1/6)/2$ with $s=\tau/\beta$. The zero mode contributes $G(i\omega_0)/\beta$ without subtraction. A static contribution from degenerate states can survive at the bosonic zero frequency even when its commutator spectral weight vanishes.

Convergence of the residual sum can be tested by increasing $N$ at fixed moments. A constant high-frequency term, e.g., a Hartree shift, has a distributional transform and must be subtracted separately.

### Endpoint errors at fixed discontinuity

For the [half-filled atom](../examples/hubbard-atom/) the symmetry $G(-i\omega)=-G(i\omega)$ implies that restoration of $M_0=1$ yields $G(0^+)=-1/2$ exactly for any symmetric cutoff. This cancellation is absent for a single level at $e=0.75$ with $\beta=8$. At $N=4$ the two-moment endpoint error is $0.001357$, compared with an occupation of $0.002473$. The two endpoint errors have opposite signs and leave the sum unchanged.

The [convergence calculation](../examples/moment-convergence/) uses exact frequency samples when testing the inverse and exact time samples when testing the forward transform. With a fixed time mesh, adding output frequencies cannot remove the interpolation error; with fixed Matsubara data, a denser output time mesh cannot supply omitted high frequencies. Vary these two cutoffs separately.

![Errors of the forward and inverse transforms for a single level. The time mesh has four intervals per positive Matsubara frequency.](figures/moment-convergence.png)

### Higher-order subtraction

`iw_to_tau_moments(values, beta, tau, moments, statistics=Statistics.fermion, atol=1e-12)` accepts consecutive complex moments $M_0,\ldots,M_{p-1}$, $p\le17$, in the same full-mesh convention. In C++ include `<zeleno/thermal.hpp>`. It uses the two analytic terms above and adds the omitted pairs of each higher power $M_k/(i\omega)^{k+1}$. Thus higher powers are never evaluated and subtracted at small frequencies.

Write the missing positive frequencies as $\omega=(2\pi/\beta)(a+j)$, with $a=(1+\mathrm{len}(\mathrm{values}))/2$ and $j=0,1,\ldots$. The integral identity

$$
(a+j)^{-k-1}=\frac{1}{k!}\int_0^\infty x^k e^{-(a+j)x}\thinspace dx
$$

turns the sum over $j$ into a geometric series. The negative-frequency partner conjugates the phase and inverse frequency factor, **not** $M_k$. `atol` controls the resulting quadrature, not the omitted asymptotic remainder. Increase the cutoff before adding terms if the first omitted frequency is still on the scale of the spectrum. Inverse-power exterior densities need not have finite higher moments.

## Finite real-time data

`fourier(time, values, omega, origin=0)` integrates a piecewise-linear trace over the supplied time interval, with phase $e^{i\omega(t-\mathrm{origin})}$. It assumes no data outside this interval. A finite observation time produces oscillations on the scale $2\pi/\Delta t_{\mathrm{obs}}$.

For a trace starting at a late time $t_0$, `origin=t0` defines the phase relative to the beginning of the trace. Each midpoint is evaluated relative to this origin. A [time-mesh warning](diagnostics.md) indicates that the spacing of the original time coordinates may be poorly resolved. Storing $t-t_0$ directly can preserve differences lost in the representation of large absolute times.

For retarded data on a common mesh $t_0,\ldots,t_{N-1}$, `TwoTime(times, columns)` accepts $N$ columns. Column $j$ contains $G^R(t_i,t_j)$ for $i=j,\ldots,N-1$, starting with the right limit. `g(i,j)` is zero before the perturbation. `g.transform(j, omega)` fixes **the earlier time** and integrates over relative time $s=t_i-t_j$ up to the last observed point. The final column has no time interval and cannot be transformed. Since the observation time depends on the column, comparisons at fixed resolution require a common relative-time cutoff.

## Quenches and complex residues

For evolution after a sudden quench use `Quench(terms)` with `Transition(energy, omega, weight)` for each excitation energy $x$, coherence frequency $\Omega$ and complex amplitude $W$. For $t_1\ge t_2\ge 0$ the two equivalent representations are

$$
G^R(t_1,t_2)=-i\sum_j W_j e^{-i\Omega_j t_2} e^{-ix_j(t_1-t_2)},\qquad
G^R(z,t_2)=\sum_j \frac{W_j e^{-i\Omega_j t_2}}{z-x_j}.
$$

`q.retarded(t1,t2)` evaluates the first expression, returning zero for $t_1<t_2$. `q.at(t2)(z)` evaluates the second. This convention differs from a Wigner transform at fixed center time. `q.time_average()` retains precisely the terms with $\Omega=0$, including degenerate coherences. This is a time average, not necessarily a thermal state.

The two time conventions generally give different frequencies as well as different amplitudes. At fixed center time $T$ the earlier time is $t_2=T-s/2$, so a single term satisfies

$$
e^{-i\Omega t_2}e^{-ixs}=e^{-i\Omega T}e^{-i(x-\Omega/2)s}.
$$

The same coherence oscillates in relative time at $x$ for a fixed earlier time and at $x-\Omega/2$ for a fixed center. For the [dimer transition](../examples/quench/) with $x=3,\Omega=-2$ these frequencies are 3 and 4. In addition, the post-quench center-time trace stops at $s=2T$ even if arbitrarily late measurements are available. A comparison of the two spectra must specify both the time convention and the lag interval.

Write $R=W e^{-i\Omega t_2}$. The contribution to $-\mathrm{Im}\thinspace G^R/\pi$ is

$$
\mathrm{Re}\thinspace R\thinspace\delta(\omega-x)
-\frac{\mathrm{Im}\thinspace R}{\pi}\mathrm{PV}\frac{1}{\omega-x}.
$$

Broadening only the real parts of the residues omits the second term. The expression `-q.at(t)(w+1j*eta).imag/np.pi` includes both contributions at Lorentzian resolution $\eta$. The equilibrium relation between the spectrum and occupation is inapplicable at fixed time after a quench.

![Spectral function after a quench in a two-site system.](quench.png)

The dimer consists of two spinless sites with hopping $J$ and interaction $4J$, initially occupied by one particle on site 1. Both spectra integrate to unity. The negative spectral weight at $t=\pi/(4J)$ (orange) is a consequence of coherent evolution. The figure uses $\eta=0.1J$; the worked example gives the unbroadened result at zero frequency.

For the earlier-time convention in time-dependent NRG see H. T. M. Nghiem and T. A. Costi, [Phys. Rev. B **101**, 075118 (2020)](https://doi.org/10.1103/PhysRevB.101.075118).

## Lesser, greater and Keldysh components

We denote the statistics by $\eta=+1$ for fermions and $\eta=-1$ for bosons. For an annihilation operator $d$ the conventions are

$$
G^<(t_1,t_2)=i\eta\langle d^\dagger(t_2)d(t_1)\rangle,\qquad
G^>(t_1,t_2)=-i\langle d(t_1)d^\dagger(t_2)\rangle .
$$

`Keldysh(times, lesser, greater, statistics=Statistics.fermion)` accepts two full square arrays on one strictly increasing mesh, with **row** $i$ for $t_1=t_i$ and **column** $j$ for $t_2=t_j$. Each entry is complex. Both triangles are required since no conjugation symmetry is imposed on mixed correlators. In C++ include `<zeleno/wigner.hpp>`.

`data(component, i, j)` returns the specified component (`Component.lesser`, `greater`, `keldysh`, `retarded` or `advanced`). With $s=t_1-t_2$ and $D=G^>-G^<$,

$$
G^K=G^>+G^<,\qquad G^R=\theta(s)D,\qquad G^A=-\theta(-s)D .
$$

The stored diagonal of $G^R$ is its right limit and that of $G^A$ its left limit. Thus $G^R-G^A=D$ off the diagonal, whereas subtraction of the stored diagonal values would give twice the jump. For one canonical orbital, $iD(t,t)=1$ and `data.occupation(i)` gives $n(t_i)=-i\eta G^<(t_i,t_i)$. A retarded function alone does not determine the occupation after a quench.

`diagnose_equal_time(data, i, atol=1e-8, measured_occupation=None)` checks the canonical anticommutator or commutator, the reality of the occupation, its lower bound zero and, for fermions, its upper bound one. An independent measurement provides a further check on the occupation. These diagonal checks do not apply to a general operator pair.

## Wigner transforms at fixed center time

For an observation interval $[t_0,t_f]$ and a fixed center time $t_0<T<t_f$, the available relative times satisfy $|s|\le L=2\min(T-t_0,t_f-T)$. For any component $X$ the finite-window Wigner transform is

$$
G^X(T,\omega)=\int_{-L}^L e^{i\omega s}W(s)
G^X(T+s/2,T-s/2)\thinspace ds .
$$

Only $s\ge0$ contributes for the retarded function and only $s\le0$ for the advanced function. The relative-time trace is `data.wigner_trace(component, center)` for a `Keldysh` table and `data.wigner_trace(center)` for a retarded `TwoTime` triangle. Both return `RelativeTime` with `lag`, `values` and `max_lag`. In contrast, `TwoTime.transform` fixes $t_2$. The transforms generally differ even for equal observation intervals.

The following calculation for the [interacting dimer](../examples/wigner/) compares two window functions over the same relative-time interval. The first array index labels $t_1$, the second $t_2$. The greater component acquires the phase of the doubly occupied state, whereas the lesser one describes propagation of the vacuum.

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

The rectangular and Hann windows give $-0.14163-0.44447i$ and $-0.11216-0.34362i$, respectively. Since the trajectory, center time and relative-time cutoff are identical, the difference is entirely due to the weighting of large relative times.

![Wigner transform at fixed center time. The arrow shows the full trace and the orange marker the shorter cutoff. Both curves use rectangular windows.](figures/wigner.png)

The center need not be a knot. Each mesh rectangle is split along its increasing diagonal. Zeleno linearly interpolates on each triangle and intersects the resulting surface with $t_1+t_2=2T$. This keeps the causal boundary on a mesh edge. For stationary data on a uniform grid it gives linear interpolation in $s$. For nonstationary data the additional error from interpolation in center time can be estimated by refining the original time mesh.

`RelativeTime(lag, values)` can also be supplied directly, with an explicit knot at zero and a one-sided or symmetric interval. `truncated(cutoff)` inserts interpolated endpoints as needed. The default `TimeWindow.rectangular` uses $W=1$. `TimeWindow.hann` uses $W=(1+\cos(\pi s/L))/2$ with the current maximum lag $L$. It evaluates three rectangular transforms at $\omega,\omega\pm\pi/L$ with weights $1/2,1/4,1/4$. Thus the taper acts on the entire interpolant, without rescaling its amplitude.

`diagnose_window(trace, omega, shorter, atol, window=TimeWindow.rectangular, target_spacing=None)` compares the supplied trace and a shorter one using the same window type. It reports the largest absolute complex change and its frequency, with `inconclusive` for a drift exceeding `atol`. The second finding gives `box_spacing`, $2\pi$ divided by the full lag span ($L$ for a causal trace, $2L$ for a symmetric trace). It is inconclusive unless a supplied upper limit is met. This nominal rectangular scale is not a bound on resolvable peak separations. A taper reduces sidelobes at the cost of a wider main peak. A comparison at different center times requires a common cutoff.

## Equilibrium fluctuation–dissipation check

`diagnose_fdt(omega, retarded, lesser, greater, temperature, statistics=Statistics.fermion, atol=1e-8)` takes **stationary frequency-domain** samples for one diagonal element at positive temperature $T_{\mathrm{bath}}$. Frequencies are relative to the chemical potential. It checks $G^>-G^<=D_R=2i\thinspace\mathrm{Im}\thinspace G^R$, $\mathrm{Re}\thinspace G^K=0$, and, with $u=\tanh[\omega/(2T_{\mathrm{bath}})]$,

$$
G^K=uD_R\quad\text{(fermions)},\qquad D_R=uG^K\quad\text{(bosons)} .
$$

The inverse bosonic relation avoids dividing by zero. At zero frequency it tests only $D_R=0$ and cannot determine a static fluctuation. Each finding reports the largest absolute residual and its frequency. All components must have a common normalization, including any $2\pi$ factors. Time truncation convolves the spectra in frequency and does not commute with the thermal factor. Even equilibrium data can therefore fail this test after windowing. It is not a causality test for a transient state.

In the [shifted resonance](../examples/fluctuation/) a displacement of the distribution function by $0.25$ at temperature $0.25$ preserves $G^>-G^<=D_R$ but gives a maximum thermal residual of $0.9242$ for the unit-width level. Shifting the reference chemical potential restores agreement. A relative normalization error between the retarded and lesser or greater components can already violate the first identity.

### A bosonic test at zero frequency

In units of its natural frequency a critically damped oscillator has $G^R=1/(\omega+i)^2$. Its spectral density is odd and positive for $\omega>0$. It follows that

$$
D_R=\frac{-4i\omega}{(1+\omega^2)^2},\qquad
G^K(\omega)=\frac{D_R}{\tanh(\omega/2T)},\qquad
\lim_{\omega\to0}G^K(\omega)=-8iT .
$$

The continuous limit fixes the regular value at zero frequency. The two components follow from their sum and difference:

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
