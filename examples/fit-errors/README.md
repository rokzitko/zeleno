# Correlated errors in the quasiparticle half-width

In an impurity calculation each statistical bin generally contains the Green's function at all measured frequencies. Dyson inversion couples the errors in its real and imaginary parts, and the fit to the self-energy combines different frequencies. The resulting covariance enters the uncertainty of the quasiparticle width.

## Order of averaging, inversion and fitting

Each row specifies the amplitude of a synthetic low-energy self-energy in one independent bin. The simulated measurements are the resulting propagators, with a constant bare hybridization width of $0.25$. The estimator $\Sigma=G_0^{-1}-G^{-1}$ is evaluated using the mean measured $G$. Inversion and averaging do not commute.

The four simulated measurements and the estimator at frequencies $\omega_j=j/8$, $j=-3,\ldots,3$, are

$$
G_b(\omega)=\frac{1}{\omega+0.25i-a_b[-2\omega-i(0.01+\omega^2)]},
\qquad \widehat\Sigma=\omega+0.25i-\frac{1}{\overline G}.
$$

The bar denotes the average over the four bins at each frequency. For each deletion the mean, the inverse and the fit on $|\omega|\le0.375$ are recomputed. The fit functions are $\mathrm{Re}\thinspace\widehat\Sigma=A+B\omega$ and $-\mathrm{Im}\thinspace\widehat\Sigma=c+d\omega^2$, with $Z=1/(1-B)$. The mean amplitude is one, but the mean propagator differs from the propagator at that amplitude.

## Expected results

| $Z$ | $c$ | Error in $Z$ | Error in $c$ | Covariance |
|---:|---:|---:|---:|---:|
| 0.34602458 | 0.01425527 | 0.04041178 | 0.00318532 | -0.0000340949 |

The reference uses explicit bin deletion and separate polynomial fits on
the same seven points. Inverting before averaging gives $Z=1/3$, $c=0.01$ instead. This difference is present even with perfectly accurate fits to each bin.

![Delete-one estimates and contours of constant total half-width. The diamond marks the full fit. The shaded band spans one jackknife standard error on either side of the full estimate.](../../docs/figures/fit-errors.png)

## Interaction and total half-widths

In Python `propagate` computes $Zc$ on the central values and again for every matching replica. The C++ estimator returns the product as a third observable in the same `jackknife` call. The result is $0.004933\pm0.001109$. The negative covariance reduces the variance of the product relative to independent error propagation at first order. The returned error uses the products themselves.

The bath also contributes to the width. The linearized denominator is $\omega/Z+i(0.25+c)$, so the total half-width in this approximation is $Z(0.25+c)=0.09144\pm0.01037$. The four replicas give $0.08173$, $0.09108$, $0.09459$ and $0.09770$. The bath width is fixed, but its contribution to the quasiparticle width fluctuates through $Z$. The statistical errors refer to a fixed fit interval. The dependence on the interval width provides a separate test of the low-energy expansion.
