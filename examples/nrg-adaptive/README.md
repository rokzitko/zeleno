# Adaptive broadening of a narrow line and an elastic pole

An NRG transition hardly moving under a shift of the logarithmic grid can be much sharper than nearby discretization features. Using the same logarithmic width for all transitions would hide that distinction. A line exactly at zero needs separate treatment, since its logarithm is undefined.

## Extract the two widths

Compile `example.cpp` or run `python example.py`. Each row describes one twist, with one inelastic line and a pole at zero. The columns give twist $z$, transition energy $e$, sensitivity $s$, inelastic weight and elastic weight. For $s=|\partial e/\partial z|/|e|$ the first pass uses $b=\alpha s/N_z$. On the half-axis containing the line its kernel is

$$
L_b(\omega,e)=\frac{\exp[-(\log|\omega/e|/b-b/4)^2]}{b\sqrt\pi\thinspace|\omega|}.
$$

Here $\Lambda=2$, $T=0.1$, $\alpha=1$ and $N_z=2$. The logarithmic widths are $0.02$ and $0.12$.
The first pass gives integrated weights $0.4$ and $0.35$ in the two lines and returns
$W_0=0.25$ separately. In particular, zero regular density at $\omega=0$ does not mean zero elastic weight.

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

## Reading the peak heights

At its own energy a line contributes $w\exp(-b^2/16)/(N_z b\sqrt\pi |e|)$. The larger height on the negative side mostly reflects the sixfold difference in width, not six times the weight. The final value at zero exceeds the elastic contribution because both inelastic peaks have thermal tails. `adaptive_convolve` resolves the narrow peak on an internal mesh; using just these five output values to perform the integral would overcount it. Repeat with `refinement=2` to test that discretization.
