# Propagating the error in a Green's function to a quasiparticle fit

Run `python example.py`. Each row sets the amplitude of a synthetic
low-energy self-energy in one independent bin. The measurements are the
resulting propagators. The bare propagator has a constant bath width of
$0.25$. Average the measured $G$ before computing $\Sigma=G_0^{-1}-G^{-1}$.
Inverting each bin first would give a different estimate.

The columns give $Z$, damping, their two standard errors and their covariance.
The reference uses explicit bin deletion and separate polynomial fits on
the same seven points. The errors describe fluctuations between bins at
fixed fit width. They do not measure the validity of the fit model.
