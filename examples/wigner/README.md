# Time step and window length after an interacting quench

For the interacting dimer of the earlier-time quench example, convergence with respect to the time step can be studied independently of the finite duration of the measurement. We compare two relative-time intervals at the same center time and refine the time mesh at fixed interval lengths.

## Center and relative times

Each input row specifies the interaction $U$, center time $T$, frequency $\omega$, shorter relative-time cutoff and number of intervals on $[0,2T]$. A single spinless fermion is initially localized on site 1. At $t=0$ the Hamiltonian changes to $H=c_1^\dagger c_2+c_2^\dagger c_1+U n_1 n_2$ with $U=4$. Between the operator insertions the lesser Green's function on site 1 describes propagation of the vacuum and the greater function that of the doubly occupied state, with phase $e^{-iUs}$. At center time $T$ and relative time $s$,

$$
G^<=\frac{i}{2}(\cos s+\cos 2T),\qquad
G^>=-\frac{i}{2}e^{-iUs}(\cos s-\cos 2T).
$$

Here $t_1=T+s/2$ and $t_2=T-s/2$. The equal-time occupation is $\cos^2 T=0.5353686\ldots$, checked independently of the transform. Since both times must lie in the recorded interval, the largest positive lag is $2T$. For $L\le2T$ evaluate

$$
G_L^R(T,\omega)=\int_0^L e^{i\omega s}
\left[G^>(T+s/2,T-s/2)-G^<(T+s/2,T-s/2)\right]\thinspace ds.
$$

![The arrow follows increasing relative time at fixed center time. The orange point marks the shorter cutoff. The dots on the right are the two transforms at the probe frequency.](../../docs/figures/wigner.png)

## Expected results

The columns give the number of time steps, the real and imaginary parts
of the rectangular retarded Wigner transform and its absolute change
when reducing the upper lag from $1.5$ to $1$. At $T=0.75$ and
$\omega=0.37$ exact integration to $1.5$ gives
$-0.0518358653553-0.505513001344i$. Mesh refinement brings the result
closer to this value, but the window dependence persists.

| Intervals | Real | Imaginary | Window drift |
|---:|---:|---:|---:|
| 32 | -0.05155619 | -0.50533241 | 0.10830288 |
| 64 | -0.05176596 | -0.50546787 | 0.10853030 |
| 128 | -0.05181839 | -0.50550172 | 0.10858645 |

The reference table integrates the linear interpolant. At lag $j\Delta t$
the formula above applies directly for even $j$. For odd $j$ the center
lies between two samples at that lag: replace $\cos 2T$ by
$\cos 2T\cos\Delta t$.

## Time discretization and frequency resolution

Doubling the number of intervals reduces the complex error at fixed $L$ approximately fourfold. The change with $L$ remains an order of magnitude above the diagnostic tolerance $0.01$ because the isolated dimer has persistent oscillations. The Hann window used for the additional result in the comments weights the signal by $(1+\cos(\pi s/L))/2$. Suppression of the sidelobes is accompanied by a change in frequency resolution.
