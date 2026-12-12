# Comparing two self-energy estimates before clipping

The equation of motion gives several equivalent self-energy estimators for exact correlators. Broadening each transition first can break that equivalence. Does positive spectral weight of the measured electron guarantee a causal ratio?

## Deliberately unequal linewidths

Compile `example.cpp` or run `python example.py`. The input lists five probe frequencies. For a half-filled Hubbard atom with $U=2$, broaden
the poles at $-1$ and $1$ with different Lorentzian half-widths $0.3$ and
$0.1$. This deliberately breaks particle-hole symmetry in the broadened data.
Use the same width for a given transition in all correlators.

Use $q=2n_\downarrow d_\uparrow$ and include the chemical potential in the one-particle term. Only the upper transition contributes to $F=G_{qd}=G_{dq}$ and $C=G_{qq}$:

$$
F=\frac1{\omega-1+0.1i},\qquad
G=\frac{1}{2(\omega+1+0.3i)}+\frac F2,\qquad C=2F.
$$

The Hartree term is one. Substituting these **complex** functions gives

$$
\Sigma_s=1+C-F^2/G=1+\frac1{\omega+0.2i},\qquad
\Sigma_r=\frac FG=\Sigma_s+\frac{0.1i}{\omega+0.2i}.
$$

## Expected results

The ratio damping is $(0.2-0.1\omega)/(\omega^2+0.04)$. It changes sign above 2; only the last point violates causality. With a damping floor of $0.01$:

| Estimate | Violations | Changed | Minimum raw | Minimum after |
|---|---:|---:|---:|---:|
| Ratio | 1 | 1 | -0.01106195 | 0.01 |
| Symmetric | 0 | 0 | 0.02212389 | 0.02212389 |

The largest difference, $0.5$ at zero, is **not** where the sign fails. `scan_self_energy` locates the worst ratio damping at 3. Raising the floor to $0.03$ would change even the symmetric estimate.

## Losing phase information

At zero the symmetric damping is 5. Using only spectral parts gives $-\mathrm{Im}\thinspace C+(\mathrm{Im}\thinspace F)^2/\mathrm{Im}\thinspace G=0.145631\ldots$ instead. The latter is a Schur complement of a positive spectral matrix; its sign is protected, its magnitude need not agree. `spectral_self_energy` also reconstructs a real part. Since the five-point table ends at nonzero absorption we select subtracted endpoint values explicitly. Those values do not describe the physical limit of a hard band edge.
