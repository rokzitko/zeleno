# How much of a measured self-energy should enter the fit?

`input.dat` contains a synthetic measurement of frequency and the two components of a retarded self-energy. The generator adds seeded noise to a local expansion with $\mathrm{Re}\thinspace\Sigma=0.1-2\omega+8\omega^3$ and $-\mathrm{Im}\thinspace\Sigma=0.001+\omega^2+2\omega^4$. It models a limited energy interval, not a global causal continuation.

Fit the slope at zero in symmetric windows. The underlying residue is $Z=[1-\partial_\omega\mathrm{Re}\thinspace\Sigma(0)]^{-1}=1/3$. Read half-width, linear and cubic estimates of $Z$, damping intercept from a fit against $\omega^2$ and combined RMS residual for the cubic option. The reference solves the least-squares problems independently with NumPy.

![Linear fit drift and the cubic estimate](../../docs/figures/measured-sigma.png)

The broadest linear fit absorbs part of the cubic term into its slope. The narrowest fits are most sensitive to noise. The cubic option changes only the real-part model. Compare half-widths 0.0625 and 0.25: the linear residue drifts by more than 0.005 and the inner damping is below the assumed resolution 0.0015. Neither window drift nor a small residual is a statistical error bar. With paired measurements, repeat each fit after deleting one whole bin at a time.
