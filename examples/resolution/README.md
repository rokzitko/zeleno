# Sensitivity to four spectral processing choices

Run `python example.py`. The input gives line positions and weights.
The reference observable is $-\mathrm{Im}\thinspace G(0.5i)$ from a Gaussian
of width $0.5$ on each line, tabulated every $0.25$ on $[-1.5,1.5]$,
with linear interpolation and zero exterior density.

After the reference value the program prints four signed shifts. In order:
split the lines between adjacent grid points before broadening; use Steffen
interpolation; increase the Gaussian width to $0.65$; continue both ends as
$A(1.5)(1.5/E)^2$. Each variation starts from the reference. The last
model adds spectral weight without renormalizing the table. These shifts
are neither independent errors nor bounds on the exact answer.
