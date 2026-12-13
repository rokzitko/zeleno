# Statistical uncertainty in a bath pole and its residue

A zero of the local propagator in a spectral gap gives rise to a pole of its inverse. In a noninteracting dimer the uncertainties in the energy and coupling of the corresponding bath orbital follow from correlated fluctuations of the measured spectral parameters.

## An exactly invertible spectrum

Each row specifies paired estimates of the lower line weight $p$ and the center $m$ of the dimer spectrum. In units of half the level splitting,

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

![The four delete-one estimates of the zero and residue are anticorrelated. The error bars give the marginal jackknife errors about the full estimate.](../../docs/figures/bath-pole.png)

## Covariance and identification of the pole

Increasing $p$ raises the energy of the zero but decreases $R$ near the mean, since $dR/dp=4-8p=-1$. This accounts for the negative covariance. The residue has dimensions of energy squared and the hopping magnitude is $\sqrt R$. Using the same search interval in every jackknife sample tests the identification of the same pole. If a sample lacks that pole, the identification has failed and omission of the sample would bias the statistics.
