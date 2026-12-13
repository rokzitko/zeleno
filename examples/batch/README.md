# Repeated evaluation of the local Green's function in DMFT

In single-band DMFT the self-energy and hence the argument $\zeta=z+\mu-\Sigma(z)$ change from one iteration to the next. The noninteracting DOS is fixed, so the interpolation coefficients and moments entering its Cauchy transform can be calculated once.

## Parabolic density of states

The input specifies $\mathrm{Re}\thinspace\zeta$ and $\mathrm{Im}\thinspace\zeta$ in units of the half-bandwidth. For the exact parabola polynomial division gives

$$
G(\zeta)=\int_{-1}^1\frac{3(1-E^2)}{4(\zeta-E)}\thinspace dE
=\frac34\left[2\zeta+(1-\zeta^2)
\lbrace\log(\zeta+1)-\log(\zeta-1)\rbrace\right].
$$

The logarithms are continued from the upper half-plane. The calculation uses a Steffen interpolant through 257 knots. `TransformPlan` stores the polynomial coefficients and moments of groups of intervals. `evaluate_into` evaluates the transform with two workers and writes the result to a contiguous complex array. Independent checks compare single-frequency and simultaneous evaluations with the Kramers–Kronig reconstruction from the signed imaginary part $-\pi A$.

![Real and negative imaginary parts of the analytic local propagator in the upper half-plane. The dots mark the five arguments of the numerical transform.](../../docs/figures/batch.png)

## Expected results

The last two columns are $\mathrm{Re}\thinspace G$ and $\mathrm{Im}\thinspace G$. Selected rows:

| $\zeta$ | Real | Imaginary |
|---|---:|---:|
| $-0.5+i0^+$ | -1.3679694524 | -1.7671458676 |
| $0+i0^+$ | 0 | -2.3561944902 |
| $i$ | 0 | -0.8561944603 |
| $3i$ | 0 | -0.3262582981 |

## Interpolation error

At real knots the imaginary part is exactly $-\pi A(\omega)$. On the imaginary axis the real part vanishes by symmetry. At $i$ the exact parabola gives $3/2-3\pi/4=-0.8561944902$. The small difference from `reference.dat`, obtained by direct integration of the interpolant, originates near the band edges. Comparison with `s(zeta)` at fixed mesh isolates the error of the transform plan. Mesh refinement tests the representation of the DOS and requires a new plan.
