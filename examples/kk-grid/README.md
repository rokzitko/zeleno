# How far must the imaginary part be known?

`generate.py` samples the signed imaginary part of $G^R=1/(\omega-0.25+0.5i)$ at spacing $1/64$. Retain first $|E|\le 1$ and then $|E|\le 4$, keeping the output mesh fixed at every point of the smaller window. For a vanishing static term,

$$
\mathrm{Re}\thinspace G^R(\omega)=\frac{1}{\pi}\mathcal P\int
\frac{\mathrm{Im}\thinspace G^R(E)}{E-\omega}\thinspace dE .
$$

Read frequency, two reconstructions, then their signed errors relative to the infinite-band answer. The wider input reduces the systematic drift towards the edges. Finer spacing alone cannot supply the missing tails. `reference.py` integrates by parts, using the logarithm and the slopes of the linear interpolant.

![Dispersion error for two cutoffs](../../docs/figures/kk-grid.png)

At the two outermost points of the **short** input the hard cutoff has a divergent transform. Only there the explicit `subtracted` convention removes the entire endpoint ordinate before integration. Those two error markers compare a diagnostic with the analytic curve; exclude them when estimating interior accuracy. The default physical mode rejects these endpoints. Do not feed a positive spectral density into this formula.
