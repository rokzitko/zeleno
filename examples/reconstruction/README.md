# Constrained estimation of discrete spectral weights

For a canonical orbital the anticommutation relation fixes the zeroth moment to unity. Here the first moment is independently known to vanish, whereas the measured spectrum contains a negative weight at zero energy. The input gives the fixed energies $E_j$, measured weights $w_j$ and independent standard errors $\sigma_j$.

## Positivity and moment constraints

Setting the central weight to zero gives $M_0=0.84$ and $M_1=-0.12$. A subsequent rescaling could restore the normalization but would leave a finite first moment. Both sum rules enter the constrained least-squares problem

$$
\chi^2=\sum_j\frac{(w'_j-w_j)^2}{\sigma_j^2},\qquad
w'_j\ge0,\quad\sum_j w'_j=1,\quad\sum_j E_j w'_j=0 .
$$

The central line reaches the positivity bound. For the other lines stationarity gives $w'_j-w_j=\sigma_j^2(a+bE_j)$. Opposite energies have equal errors, so the two constraints decouple: $a=0.16/0.0232$ and $b=0.12/0.0208$. The unconstrained central prediction $-0.06+0.02^2 a$ is indeed negative.

![Measured weights with standard errors and the constrained fit. The largest change in units of the error occurs at zero energy.](../../docs/figures/reconstruction.png)

## Expected results

| Energy | Fitted weight | Signed change in units of $\sigma_j$ |
|---:|---:|---:|
| -1 | 0.41127321 | 0.11273 |
| -0.5 | 0.08641910 | 0.16048 |
| 0 | 0 | 3.00000 |
| 0.5 | 0.09564987 | 0.39125 |
| 1 | 0.40665782 | 1.26658 |

## Redistribution of spectral weight

The outer line at positive energy acquires most of the missing weight because its uncertainty is relatively large and its energy gives it a large contribution to the first moment. A vanishing first moment does not imply reflection symmetry. The change of three standard deviations at the center warrants examination of the original data; the fitted zero alone does not establish a gap. Both parts of the retarded Green's function follow from the same fitted residues via `fit.spectrum(z)`.
