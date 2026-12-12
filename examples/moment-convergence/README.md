# How many Matsubara moments are useful?

An inverse transform can reproduce the fermion jump exactly and still give an inaccurate occupation. A level above the chemical potential tests both endpoints without the exact cancellation at particle-hole symmetry. We can vary the time spacing and frequency cutoff independently because both representations are known.

## Two independent comparisons

Run `python example.py` or compile `example.cpp`. Each row gives the level energy $e$, inverse temperature $\beta$, number $N$ of positive frequencies and number of equal time intervals. For $e=0.75$, $\beta=8$,

$$
G(z)=\frac1{z-e},\qquad G(\tau)=-\frac{e^{-e\tau}}{1+e^{-\beta e}},
\qquad M_k=e^k .
$$

The endpoint sum is $-1$, while the occupation is just $-G(\beta^-)=1/(1+e^6)\simeq0.002473$. `diagnose_jump` checks the sum. For the forward calculation integrate the linear interpolant through the exact time samples and compare with $G(i\pi/\beta)$. For the inverse calculation **start afresh** with exact frequencies $n=-N,\ldots,N-1$ and compare with $G(0^+)$.

## Expected absolute errors

| $N$ | Forward | Inverse, $M_0,M_1$ | Inverse, $M_0,\ldots,M_3$ |
|---:|---:|---:|---:|
| 4 | 0.013819 | 0.00135664 | 0.000044168 |
| 8 | 0.003459 | 0.00017757 | 0.000001498 |
| 16 | 0.000865 | 0.00002247 | 0.000000048 |

The forward reference integrates each straight segment at high precision. For $p$ moments the inverse reference sums the exact omitted remainder in frequency pairs:

$$
\left|\frac{2}{\beta}\sum_{n=N}^\infty
\mathrm{Re}\left[\frac{(e/i\omega_n)^p}{i\omega_n-e}\right]\right|.
$$

## Why the rates differ

Halving the time step reduces the interpolation error by about four. For even $p$ the first omitted inverse power is odd and purely imaginary at $\tau=0$, so it cancels between partners. Summing the next power gives an error of order $N^{-(p+1)}$: factors of eight and 32 here. At $N=4$ the two-moment error is already more than half the occupation. Additional moments help only when they are known reliably and the omitted frequencies are in the asymptotic regime.
