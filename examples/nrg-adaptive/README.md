# Adaptive broadening of a narrow line and an elastic pole

The sensitivity of an NRG transition energy to a shift of the logarithmic mesh provides an estimate of its discretization broadening. A transition with weak twist dependence can be resolved more sharply than nearby discretization features. A strictly elastic contribution must be treated separately because the logarithmic kernel is undefined at zero.

## Transition-dependent widths

Each input row corresponds to one twist, with one inelastic transition and a pole at zero. The columns give twist $z$, transition energy $e$, sensitivity $s$, inelastic weight and elastic weight. For $s=|\partial e/\partial z|/|e|$ the first broadening step uses $b=\alpha s/N_z$. On the half-axis containing the transition, the kernel is

$$
L_b(\omega,e)=\frac{\exp[-(\log|\omega/e|/b-b/4)^2]}{b\sqrt\pi\thinspace|\omega|}.
$$

Here $\Lambda=2$, $T=0.1$, $\alpha=1$ and $N_z=2$. The logarithmic widths are $0.02$ and $0.12$.
The first pass gives integrated weights $0.4$ and $0.35$ in the two lines and returns
$W_0=0.25$ separately. In particular, zero regular density at $\omega=0$ does not mean zero elastic weight.

![Adaptive widths resolve the narrow negative-energy transition. After convolution the elastic pole contributes only part of the central density.](../../docs/figures/nrg-adaptive.png)

## Expected results

The final pass convolves the full measure with the negative Fermi derivative $C(v)=1/[4\sigma\cosh^2(v/2\sigma)]$ at $\sigma=0.3T$.
The elastic pole alone contributes $W_0/(4\sigma)=2.08333\ldots$ at the origin.

| Frequency | Regular first pass | Final density |
|---:|---:|---:|
| -0.10 | 112.835096 | 3.623654 |
| 0 | 0 | 2.918579 |
| 0.05 | $7.52\times10^{-14}$ | 2.748444 |
| 0.10 | 16.440726 | 3.153372 |
| 0.15 | 0.000148 | 1.653496 |

The reference columns are from NRG Ljubljana `broaden` 2026.12, using these two runs,
the five output frequencies and either no final pass or `-x 0.3`. No solver installation is needed.

## Peak heights and integrated weights

At its transition energy a line contributes $w\exp(-b^2/16)/(N_z b\sqrt\pi |e|)$. The larger peak at negative energy is primarily due to the sixfold difference in widths. The final density at zero exceeds the elastic contribution because both inelastic peaks have thermal tails. `adaptive_convolve` integrates the narrow peak on an internal mesh; quadrature on the five output frequencies alone would overestimate its weight. The setting `refinement=2` provides a convergence test.
