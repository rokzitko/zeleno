# Cutoff dependence of a Kramers–Kronig reconstruction

The effect of a finite frequency interval on the reconstructed real part can be isolated at fixed mesh spacing. `generate.py` samples the signed imaginary part of $G^R=1/(\omega-0.25+0.5i)$ at intervals of $1/64$. Both reconstructions are evaluated on the mesh of the smaller interval, with input restricted to $|E|\le 1$ and $|E|\le 4$, respectively. For a vanishing static term,

$$
\mathrm{Re}\thinspace G^R(\omega)=\frac{1}{\pi}\mathcal P\int
\frac{\mathrm{Im}\thinspace G^R(E)}{E-\omega}\thinspace dE .
$$

The output gives the frequency, the two reconstructions and their signed deviations from the infinite-band result. Extending the input interval reduces the systematic error near the edges. Mesh refinement alone cannot recover the missing tails. The reference calculation uses integration by parts with the slopes of the linear interpolant.

![The shaded interval is the shorter input window. The two isolated dots give its endpoint errors with the subtracted prescription.](../../docs/figures/kk-grid.png)

At the endpoints of the shorter interval the abrupt cutoff produces a logarithmically divergent transform. At these two frequencies only, the `subtracted` prescription subtracts the endpoint value from the integrand's numerator throughout the interval. The corresponding deviations in the figure refer to this modified integral and do not measure the interior accuracy. The default prescription rejects the divergent endpoints. The required input is the signed imaginary part, $-\pi A$.
