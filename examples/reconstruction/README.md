# Repairing a noisy set of lines

The anticommutator fixes the mass of a canonical orbital to one. Suppose the first moment is independently known to vanish, but measured line intensities include a negative central peak. How should the other lines move? Run `python example.py` or compile `example.cpp`. `input.dat` gives fixed energies $E_j$, measured masses $w_j$ and independent standard errors $\sigma_j$.

## Fit the whole spectrum

Clipping the central weight to zero leaves $M_0=0.84$ and $M_1=-0.12$. A subsequent rescaling could fix the first number but not the second. Instead minimize

$$
\chi^2=\sum_j\frac{(w'_j-w_j)^2}{\sigma_j^2},\qquad
w'_j\ge0,\quad\sum_j w'_j=1,\quad\sum_j E_j w'_j=0 .
$$

The central line reaches the positivity bound. For the other lines stationarity gives $w'_j-w_j=\sigma_j^2(a+bE_j)$. Opposite energies have equal errors, so the two constraints decouple: $a=0.16/0.0232$ and $b=0.12/0.0208$. The unconstrained central prediction $-0.06+0.02^2 a$ is indeed negative.

## Expected results

| Energy | Fitted mass | Signed change in units of $\sigma_j$ |
|---:|---:|---:|
| -1 | 0.41127321 | 0.11273 |
| -0.5 | 0.08641910 | 0.16048 |
| 0 | 0 | 3.00000 |
| 0.5 | 0.09564987 | 0.39125 |
| 1 | 0.40665782 | 1.26658 |

## What survives the correction?

The positive outer line absorbs most of the missing mass because it is relatively uncertain and can correct the negative first moment efficiently. Zero first moment does not imply reflection symmetry. The three-standard-deviation change at the center deserves investigation in the raw data. A fitted zero alone does not establish a physical gap. Evaluate `fit.spectrum(z)` for the retarded function; both quadratures must follow from the same corrected residues.
