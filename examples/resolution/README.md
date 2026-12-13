# Numerical resolution of a two-pole spectrum

For two symmetric poles with known energies and weights, the imaginary-axis propagator can be evaluated exactly. Its value inferred from a broadened spectrum also depends on the binning, interpolation, linewidth and treatment of the tails. These dependences are compared at an imaginary frequency comparable to the pole energy.

## Choice of reference spectrum

The input specifies the pole energies and residues. For the reference calculation each pole is broadened with a Gaussian of width $0.5$. The density is tabulated at intervals of $0.25$ on $[-1.5,1.5]$, interpolated linearly and set to zero outside this interval. The observable is $-\mathrm{Im}\thinspace G(0.5i)$.

For $\eta=0.5$ the kernel is positive and largest near zero:

$$
Y=-\mathrm{Im}\thinspace G(i\eta)
=\int\frac{\eta A(E)}{\eta^2+E^2}\thinspace dE,\qquad
A_b(E)=\sum_{j=\pm}\frac{\exp[-(E-j\thinspace0.625)^2/b^2]}{2b\sqrt\pi}.
$$

The unbroadened poles give $Y=0.5/(0.25+0.625^2)=0.7804878\ldots$. To isolate individual numerical effects, each variation is compared with the same tabulated Gaussian spectrum at $b=0.5$.

## Expected results

The first column is $Y_{\rm ref}=0.9121602321$. The next four are signed changes $Y-Y_{\rm ref}$ in this order:

| Change | Shift |
|---|---:|
| Redistribution of each line between adjacent knots | +0.00394875 |
| Steffen interpolation at fixed knots | -0.00112138 |
| Increase of $b$ to 0.65 | +0.00558034 |
| Continuation at both ends with $A(1.5)(1.5/E)^2$ | +0.00550153 |

![Linearly interpolated spectra for two Gaussian widths and the signed changes in the imaginary-axis observable under four separate variations.](../../docs/figures/resolution.png)

## Systematic dependence on the spectral representation

Splitting a line midway between knots preserves its weight and mean energy but increases its variance by $0.125^2$. A wider Gaussian moves some weight closer to the maximum of the probe kernel. The exterior model adds positive weight without renormalization. Several of these changes affect the same part of the spectrum, so there is no justification for adding the shifts in quadrature. Even the largest shift is much smaller than the difference from the unbroadened result.
