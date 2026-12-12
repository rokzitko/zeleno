# Comparing two self-energy estimates before clipping

Run `python example.py`. For a half-filled Hubbard atom with $U=2$, broaden
the poles at $-1$ and $1$ with different Lorentzian half-widths $0.3$ and
$0.1$. This deliberately breaks particle-hole symmetry in the broadened data.
Use the same width for a given transition in all correlators.

The symmetric estimate is $1+1/(\omega+0.2i)$. The ratio differs from it by
$0.1i/(\omega+0.2i)$, so its damping becomes negative above $\omega=2$.
The output gives the number of sign violations, the number of points changed
by the floor, the minimum original damping and the minimum corrected damping.
The program also prints the largest discrepancy between the original
estimators, $0.5$ at zero frequency.
