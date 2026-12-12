# From Green function errors to a quasiparticle width

An impurity calculation usually measures an entire Green function in each statistical bin. Inverting it correlates errors in the real and imaginary parts; fitting a slope then mixes frequencies. How do these correlations affect the inferred quasiparticle width?

## Specify the estimator first

Run `python example.py` or compile `example.cpp`. Each row sets the amplitude of a synthetic
low-energy self-energy in one independent bin. The measurements are the
resulting propagators. The bare propagator has a constant bath width of
$0.25$. Average the measured $G$ before computing $\Sigma=G_0^{-1}-G^{-1}$.
Inverting each bin first would give a different estimate.

For $j=-3,\ldots,3$ set $\omega_j=j/8$. The four simulated measurements and the estimator are

$$
G_b(\omega)=\frac{1}{\omega+0.25i-a_b[-2\omega-i(0.01+\omega^2)]},
\qquad \widehat\Sigma=\omega+0.25i-\frac{1}{\overline G}.
$$

The bar averages the four bins at each frequency. For each deletion recompute the mean, the inverse, and the same fit on $|\omega|\le0.375$. Fit $\mathrm{Re}\thinspace\widehat\Sigma=A+B\omega$ and $-\mathrm{Im}\thinspace\widehat\Sigma=c+d\omega^2$, and report $Z=1/(1-B)$. The mean of the input amplitudes is one, but the mean propagator is not the propagator at that amplitude.

## Expected results

| $Z$ | $c$ | Error in $Z$ | Error in $c$ | Covariance |
|---:|---:|---:|---:|---:|
| 0.34602458 | 0.01425527 | 0.04041178 | 0.00318532 | -0.0000340949 |

The reference uses explicit bin deletion and separate polynomial fits on
the same seven points. Inverting before averaging gives $Z=1/3$, $c=0.01$ instead. This difference is present even with perfectly accurate fits to each bin.

## Interaction and total half-widths

In Python `propagate` computes $Zc$ on the central values and again for every matching replica. The C++ estimator returns the product as a third observable in the same `jackknife` call. The result is $0.004933\pm0.001109$. The negative covariance reduces the variance of the product relative to independent error propagation at first order. The returned error uses the products themselves.

The bare bath also contributes: the linearized denominator is $\omega/Z+i(0.25+c)$, so the total half-width in this approximation is $Z(0.25+c)=0.09144\pm0.01037$. The four replicas give $0.08173$, $0.09108$, $0.09459$ and $0.09770$. The bath width is fixed, but its contribution to the quasiparticle width fluctuates through $Z$. These are statistical errors at a fixed window; vary the window separately to test the low-energy expansion.
