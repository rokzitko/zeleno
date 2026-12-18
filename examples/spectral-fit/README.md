# Fitting a normalized spectrum to complex samples

Suppose a local orbital has transitions only at $-1,0,1$. Can nonnegative residues with unit sum account for the measured $G(iy)$? The input gives $y$, real and imaginary parts and a common error scale for the two components at each frequency. The fit minimizes the sum of squared complex residuals in these units.

Write $p$ for the central weight and $d$ for the difference between the negative- and positive-energy weights. Then

$$
\mathrm{Re}\thinspace G(iy)=\frac{d}{1+y^2},\qquad
-\mathrm{Im}\thinspace G(iy)=\frac{y}{1+y^2}+\frac{p}{y(1+y^2)}.
$$

All three real parts give $d=-0.45$. The imaginary parts would require $p=-0.05$. Each residual is smallest on the feasible interval at $p=0$, compatible with the measured difference. The fitted weights are therefore $0.275,0,0.725$. The output gives $y$, the two fitted components and the residual magnitude divided by its error scale. The three pulls give $\chi^2=5.25$.

![The two outer residues reproduce the dispersive part. Adding positive weight at zero would move every imaginary part farther from the data.](../../docs/figures/spectral-fit.png)

The support assumption matters: the imaginary part also decreases in magnitude if the outer lines move to larger absolute energies. A fit at prescribed energies cannot exclude that possibility.
