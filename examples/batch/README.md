# Repeated local propagators

In single-band DMFT the self-energy changes at every iteration, but the noninteracting density of states usually stays fixed. What can be reused when the argument $\zeta=z+\mu-\Sigma(z)$ changes? The local Green function is a Cauchy transform of that same density at each new $\zeta$.

## A band with an analytic check

Compile `example.cpp` or run `python example.py`. `input.dat` supplies $\mathrm{Re}\thinspace\zeta$ and $\mathrm{Im}\thinspace\zeta$ in units of the half-bandwidth. For the exact parabola one obtains by polynomial division

$$
G(\zeta)=\int_{-1}^1\frac{3(1-E^2)}{4(\zeta-E)}\thinspace dE
=\frac34\left[2\zeta+(1-\zeta^2)
\lbrace\log(\zeta+1)-\log(\zeta-1)\rbrace\right].
$$

Take the logarithms from the upper half-plane. The code samples the band at 257 knots and constructs a Steffen interpolant. `TransformPlan` caches its panel shapes and moments of groups of panels. `evaluate_into` fills a contiguous complex array using two workers. The other calls check scalar evaluation, batch return values and KK reconstruction from **signed** $-\pi A$.

## Expected results

The last two columns are $\mathrm{Re}\thinspace G$ and $\mathrm{Im}\thinspace G$. Selected rows:

| $\zeta$ | Real | Imaginary |
|---|---:|---:|
| $-0.5+i0^+$ | -1.3679694524 | -1.7671458676 |
| $0+i0^+$ | 0 | -2.3561944902 |
| $i$ | 0 | -0.8561944603 |
| $3i$ | 0 | -0.3262582981 |

## Interpreting a discrepancy

At real knots the imaginary part is exactly $-\pi A(\omega)$. Along the imaginary axis the real part vanishes by symmetry. At $i$ the exact parabola gives $3/2-3\pi/4=-0.8561944902$. The small difference from the table comes from the interpolant near the endpoints. `reference.dat` uses direct integration of that interpolant. Compare against `s(zeta)` to isolate the error of the plan; refine the grid to test the band representation. Rebuild the plan only when that representation changes.
