# Time step and window length after an interacting quench

Run `python example.py`. Prepare one spinless fermion on site 1. At $t=0$
switch to $H=c_1^\dagger c_2+c_2^\dagger c_1+U n_1 n_2$ with $U=4$.
The lesser function on site 1 propagates the empty state between the two
operator insertions. The greater function propagates the doubly occupied
state, with phase $e^{-iUs}$. At center time $T$ and relative time $s$,

$$
G^<=\frac{i}{2}(\cos s+\cos 2T),\qquad
G^>=-\frac{i}{2}e^{-iUs}(\cos s-\cos 2T).
$$

The columns give the number of time steps, the real and imaginary parts
of the rectangular retarded Wigner transform and its absolute change
when reducing the upper lag from $1.5$ to $1$. At $T=0.75$ and
$\omega=0.37$ exact integration to $1.5$ gives
$-0.0518358653553-0.505513001344i$. Mesh refinement brings the result
closer to this value, but the window dependence persists.

The reference table integrates the linear interpolant. At lag $j\Delta t$
the formula above applies directly for even $j$. For odd $j$ the center
lies between two samples at that lag: replace $\cos 2T$ by
$\cos 2T\cos\Delta t$.
