# Causality of two equation-of-motion self-energy estimators

Self-energy estimators related by the equation of motion are equivalent for exact correlators. Broadening the individual transitions can break this equivalence. In particular, positivity of the electron spectral function does not guarantee causality of a ratio of two broadened propagators.

## Unequal transition widths

The input specifies five frequencies. For the half-filled Hubbard atom at $U=2$, the poles at $-1$ and $1$ are assigned Lorentzian half-widths $0.3$ and $0.1$, respectively. This choice breaks particle-hole symmetry in the broadened data. Each transition has the same width in all correlators.

With $q=2n_\downarrow d_\uparrow$ and the chemical potential included in the one-particle term, only the upper transition contributes to $F=G_{qd}=G_{dq}$ and $C=G_{qq}$:

$$
F=\frac1{\omega-1+0.1i},\qquad
G=\frac{1}{2(\omega+1+0.3i)}+\frac F2,\qquad C=2F.
$$

The Hartree term is one. Substituting these **complex** functions gives

$$
\Sigma_s=1+C-F^2/G=1+\frac1{\omega+0.2i},\qquad
\Sigma_r=\frac FG=\Sigma_s+\frac{0.1i}{\omega+0.2i}.
$$

![Unequally broadened Hubbard lines and the high-frequency damping. The ratio estimator gives negative damping above 2.](../../docs/figures/estimator-comparison.png)

## Expected results

The ratio damping is $(0.2-0.1\omega)/(\omega^2+0.04)$. It changes sign above 2; only the last point violates causality. With a damping floor of $0.01$:

| Estimate | Violations | Changed | Minimum raw | Minimum after |
|---|---:|---:|---:|---:|
| Ratio | 1 | 1 | -0.01106195 | 0.01 |
| Symmetric | 0 | 0 | 0.02212389 | 0.02212389 |

The two estimates differ most at zero frequency, by $0.5$, whereas `scan_self_energy` locates the most negative ratio damping at $\omega=3$. A floor of $0.03$ would modify even the causal symmetric estimate.

## Dependence on the dispersive parts

At zero frequency the symmetric estimator gives a damping of 5. Retaining only the spectral parts gives $-\mathrm{Im}\thinspace C+(\mathrm{Im}\thinspace F)^2/\mathrm{Im}\thinspace G=0.145631\ldots$. The latter expression is a Schur complement of a positive spectral matrix, which constrains its sign but does not fix its magnitude. At $\omega=0$ both estimators have damping 5 and $\mathrm{Im}\thinspace G^{-1}=5.15$. The Schur complement therefore equals $(1/5+1/\Gamma)^{-1}$ with $\Gamma=5.15-5=0.15$ (see [the Dyson chapter](../../docs/dyson.md#reconstruction-from-the-spectral-matrix)). The smaller rate dominates, so the spectral estimate cannot recover a damping much larger than $\Gamma$. `spectral_self_energy` uses it only below the crossover interval, here $(0.5,2)$, and also reconstructs the real part. Since the five-point table terminates at nonzero absorption, the endpoint values use the subtracted convention and cannot be interpreted as physical limits at a sharp band edge.
