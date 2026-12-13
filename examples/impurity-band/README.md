# A finite-width band inside the parent gap

At finite magnetic impurity concentration, overlap between localized states can give rise to an impurity band. We model the two subgap bands by constant densities on intervals of half-width $w$ centered at $\pm e$, each of weight $m$. The input specifies $e,w,m$. Two flat host bands on $1<|E|<2$ carry the remaining weight. The width is an independent parameter rather than a prediction for a given impurity concentration.

The output gives $w$, total subgap weight $2m$ and two diagnostics of the positive subgap band alone:

$$
\frac{M_2}{M_0}=e^2+\frac{w^2}{3},\qquad
-\mathrm{Im}\thinspace G(e+i\eta)=\frac{m}{w}\arctan\frac{w}{\eta}.
$$

![Narrowing the band at fixed weight. The difference from the pole result is quadratic in the half-width at fixed imaginary offset.](../../docs/figures/impurity-band.png)

At fixed $\eta=0.25$ the last column approaches the pole value $m/\eta=0.4$ quadratically in $w$. Reducing $w$ by a factor of four also reduces the excess second moment by a factor of 16. The height $m/(2w)$ diverges in the narrow-band limit because the integrated weight is held fixed. For every $w>0$ the spectrum remains continuous.
