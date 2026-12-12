# Time step and window length after an interacting quench

Does a well converged time mesh suffice to resolve a transient spectrum? Compare two observation lengths at the same center time, then refine the time step at fixed lengths. The model is the same interacting dimer as in the earlier-time quench example.

## From two times to one lag

Compile `example.cpp` or run `python example.py`. Each row specifies $U$, center $T$, probe frequency $\omega$, shorter lag cutoff and number of intervals on $[0,2T]$. Prepare one spinless fermion on site 1. At $t=0$
switch to $H=c_1^\dagger c_2+c_2^\dagger c_1+U n_1 n_2$ with $U=4$.
The lesser function on site 1 propagates the empty state between the two
operator insertions. The greater function propagates the doubly occupied
state, with phase $e^{-iUs}$. At center time $T$ and relative time $s$,

$$
G^<=\frac{i}{2}(\cos s+\cos 2T),\qquad
G^>=-\frac{i}{2}e^{-iUs}(\cos s-\cos 2T).
$$

Here $t_1=T+s/2$ and $t_2=T-s/2$. The equal-time occupation is $\cos^2 T=0.5353686\ldots$, checked independently of the transform. Since both times must lie in the recorded interval, the largest positive lag is $2T$. For $L\le2T$ evaluate

$$
G_L^R(T,\omega)=\int_0^L e^{i\omega s}
\left[G^>(T+s/2,T-s/2)-G^<(T+s/2,T-s/2)\right]\thinspace ds.
$$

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

## Interpreting the two limits

Doubling the number of intervals reduces the complex error at fixed $L$ roughly fourfold. The change with $L$ remains an order of magnitude above the diagnostic tolerance $0.01$. This isolated dimer has persistent oscillations. Finer sampling cannot supply missing long times. The Hann result in the comments suppresses the signal near the shorter endpoint with $(1+\cos(\pi s/L))/2$; it changes the frequency resolution as well as the sidelobes.
