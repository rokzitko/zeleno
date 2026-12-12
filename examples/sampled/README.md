# Keep the mesh attached to the propagator

`input.dat` contains a bare level at zero evaluated at $z=\omega+0.125i$. The header records the retarded offset, so the self-energy must be evaluated at the same complex arguments. Insert a self-energy pole $\Sigma(z)=0.25/z$. For a check independent of Dyson inversion, decompose

$$
G(z)=\frac{1}{z-0.25/z}=\frac{1/2}{z+0.5}+\frac{1/2}{z-0.5}.
$$

Columns: real frequency, broadened density, real and imaginary parts. The two peaks carry equal mass on the whole line. The printed mass on $[-2,2]$ is smaller because the Lorentzian tails extend past the file. Changing the self-energy offset to zero would compare different physical arguments and is rejected.

On the imaginary axis use the same analytic self-energy, without the real-axis offset. Transform the dressed data at $\beta=8$ with the first four moments $(1,0,1/4,0)$. Particle-hole symmetry gives $-G(\beta^-)=1/2$. Integrating the linear time interpolant back checks all 128 frequencies. Python saves the time table in a temporary directory and reloads it. C++ writes it to an in-memory stream; pass a filename instead to keep a copy.
