# Sensitivity to four spectral processing choices

Suppose the measured spectrum is a pair of sharp symmetric lines. A local Green function inferred from a smoothed table can depend on several numerical choices, even if the input lines are exact. Which choices matter at an imaginary frequency comparable to the splitting?

## Use one observable for all comparisons

Compile `example.cpp` or run `python example.py`. The input gives line positions and weights.
The reference observable is $-\mathrm{Im}\thinspace G(0.5i)$ from a Gaussian
of width $0.5$ on each line, tabulated every $0.25$ on $[-1.5,1.5]$,
with linear interpolation and zero exterior density.

For $\eta=0.5$ the kernel is positive and largest near zero:

$$
Y=-\mathrm{Im}\thinspace G(i\eta)
=\int\frac{\eta A(E)}{\eta^2+E^2}\thinspace dE,\qquad
A_b(E)=\sum_{j=\pm}\frac{\exp[-(E-j\thinspace0.625)^2/b^2]}{2b\sqrt\pi}.
$$

The unsmoothed lines give $Y=0.5/(0.25+0.625^2)=0.7804878\ldots$. The numerical **reference** is instead the tabulated Gaussian calculation at $b=0.5$. Each alternative starts again from that reference.

## Expected results

The first column is $Y_{\rm ref}=0.9121602321$. The next four are signed changes $Y-Y_{\rm ref}$ in this order:

| Change | Shift |
|---|---:|
| Split each line between its two adjacent knots | +0.00394875 |
| Use Steffen interpolation at fixed knots | -0.00112138 |
| Increase $b$ to 0.65 | +0.00558034 |
| Continue both ends with $A(1.5)(1.5/E)^2$ | +0.00550153 |

## Why these are not error bars

Splitting a line midway between knots preserves its mass and mean energy but increases its second central moment by $0.125^2$. A wider Gaussian moves some weight closer to the maximum of the probe kernel. The exterior model adds positive weight without renormalizing. Several of these changes affect the same part of the spectrum. Their shifts should not be added in quadrature. Here even the largest shift is much smaller than the difference from the unbroadened result.
