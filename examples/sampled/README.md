# Frequency meshes in Dyson and Fourier transformations

For a bare level at zero energy, `input.dat` tabulates the retarded propagator at $z=\omega+0.125i$. The imaginary offset is part of the frequency specification and is recorded in the header. The self-energy $\Sigma(z)=0.25/z$ must be evaluated at the same complex frequencies. A partial-fraction expansion gives an independent check of the Dyson solution:

$$
G(z)=\frac{1}{z-0.25/z}=\frac{1/2}{z+0.5}+\frac{1/2}{z-0.5}.
$$

![Splitting of the bare resonance by a pole of the self-energy. The dots on the imaginary axis mark the first five positive Matsubara frequencies.](../../docs/figures/sampled.png)

The columns give the real frequency, the broadened spectral density and the real and imaginary parts of the propagator. Each resonance carries one half of the total weight on the real axis. The integral over $[-2,2]$ is smaller than unity because of the omitted Lorentzian tails. A self-energy specified at zero imaginary offset is rejected as incompatible with the bare propagator.

The solver table already contains complex values of $G_0$. On this mesh `bare.inverse() - g.inverse()` recovers the prescribed self-energy. `bare.self_energy(g)` also reports the cancellation factors and uses the difference of the original samples when the inverses are close. On the thermal mesh the programs reconstruct the Weiss field with `(gi.inverse() + check).inverse()`, where `check` is the sampled self-energy. All these operations preserve the coordinates and statistics.

On the imaginary axis the same analytic self-energy is evaluated at the Matsubara frequencies without any additional offset. The transformation to imaginary time at $\beta=8$ uses the first four moments $(1,0,1/4,0)$. Particle-hole symmetry implies $-G(\beta^-)=1/2$. Fourier transformation of the linear time interpolant provides a check at all 128 frequencies. Python writes and rereads the time table in a temporary directory. The C++ example uses an in-memory stream; a filename can be supplied for permanent storage.

The thermal tables use eV and a single spin component. The level includes the Hartree shift, so only the dynamical self-energy is supplied. The `Conventions` labels must agree before the Dyson operation and are retained through both Fourier transforms and the table file.
