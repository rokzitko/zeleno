# Frequency-window dependence of the quasiparticle residue

The input contains frequencies and both components of a synthetic retarded self-energy. The generator adds noise with a fixed random seed to the local expansion $\mathrm{Re}\thinspace\Sigma=0.1-2\omega+8\omega^3$ and $-\mathrm{Im}\thinspace\Sigma=0.001+\omega^2+2\omega^4$. The expansion is restricted to a finite low-energy interval and does not specify a causal continuation to high frequencies.

The slope at zero is estimated in symmetric frequency intervals. The exact residue of the underlying model is $Z=[1-\partial_\omega\mathrm{Re}\thinspace\Sigma(0)]^{-1}=1/3$. The columns give the half-width, the linear and cubic estimates of $Z$, the damping intercept from a fit against $\omega^2$ and the combined rms residual for the cubic fit. The reference solves the least-squares problems independently with NumPy.

![Linear fit drift and the cubic estimate](../../docs/figures/measured-sigma.png)

Over a broad interval the cubic term biases the slope of a linear fit, whereas over a narrow interval the statistical fluctuations dominate. The cubic option changes only the fit to the real part. Between half-widths $0.0625$ and $0.25$ the linear estimate of $Z$ changes by more than $0.005$. The damping inferred from the narrower interval lies below the assumed resolution $0.0015$. Neither the interval dependence nor the residual gives a statistical error bar. With paired measurements, the statistical uncertainty can be estimated by omitting one complete bin at a time and repeating the fit.
