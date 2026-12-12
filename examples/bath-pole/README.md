# Tracking a bath pole across independent bins

If a gap contains a zero of a local propagator, its inverse contains a pole. How accurately can the position and coupling of the corresponding bath orbital be determined from fluctuating line intensities?

## An exactly invertible spectrum

Run `python example.py` or compile `example.cpp`. Each row gives paired estimates of the lower line weight $p$
and the center $m$ of a dimer spectrum. In units of half the level splitting,

$$
G(z)=\frac{p}{z-m+1}+\frac{1-p}{z-m-1}.
$$

The local level is the first moment $m+1-2p$. Eliminating the other site gives
one bath pole at $x=m+2p-1$ with residue $R=4p(1-p)$.
The program tracks this pole in $(-0.5,0.5)$, first at the full means and then
with each row omitted. The reference uses the analytic formulas for every pair of means.
Python wraps the pole search in `jackknife_bath_pole`. The C++ program shows the estimator explicitly and computes the covariance from the returned replicas.

## Expected results

The full means are $\bar p=0.625$ and $\bar m=0.01$. For example, omitting the first row gives $p=0.65$, $m=0.02/3$, hence $x=0.306666\ldots$ and $R=0.91$. With $y=(x,R)^T$ the covariance is

$$
C=\frac34\sum_{j=1}^4(y_{(-j)}-\bar y_{(-)})(y_{(-j)}-\bar y_{(-)})^T .
$$

| $x$ | $R$ | Error in $x$ | Error in $R$ | $C_{xR}$ |
|---:|---:|---:|---:|---:|
| 0.26 | 0.9375 | 0.06390097 | 0.03233219 | -0.00204167 |

## Following the same excitation

Increasing $p$ moves the zero upward but decreases $R$ near this mean, since $dR/dp=4-8p=-1$. This explains the negative covariance. If energy units are restored the residue has units of energy squared; the hopping magnitude is $\sqrt R$. Keep the bracket fixed across deletions. A replica without the pole is a failure of the identification and must not be silently dropped from the statistics.
