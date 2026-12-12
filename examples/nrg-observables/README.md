# From four NRG twists to an occupation

`generate.py` makes a synthetic logarithmic discretization, $\Lambda=2$, with four interleaved meshes. Each twist carries 0.6 below zero, 0.3 above and 0.1 at zero. The first column is a zero-based run index, followed by energy and **integrated** weight in physical units. Average the measures with equal twist weights. For $T=0.05$ the direct occupation is

$$
n=\frac14\sum_{j=0}^3\sum_k p_{jk} f(E_{jk},T).
$$

The zero line contributes 0.05. Check unit mass and positivity before applying the peak-based NRG kernel with $\alpha=0.25$ and crossover scale 0.02. All nonzero lines lie above this scale in magnitude. The zero line uses the linear Gaussian. The reference instead broadens each run separately, then averages and integrates the linear interpolant by Gaussian quadrature.

![Single-twist oscillations and the twist average](../../docs/figures/nrg-observables.png)

Columns: frequency, first and averaged densities, then raw and smoothed occupations repeated along the curve. The wiggles diminish with twist averaging. The direct occupation approaches 0.65 at zero temperature. The two estimates at finite temperature need not agree: broadening moves weight through the thermal window. Check the printed mass before blaming the solver. Never divide the already averaged masses by four again.
