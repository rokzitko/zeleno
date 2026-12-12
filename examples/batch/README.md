# Repeated local propagators

Tabulate the normalized parabolic density $3(1-E^2)/4$ on $[-1,1]$. A local lattice calculation with a momentum-independent self-energy repeatedly needs its transform at different complex arguments. Reuse one plan as long as the density and grid are fixed. The input gives the real and imaginary parts of each argument. The output appends the two quadratures of the transform.

At real frequencies inside the band the imaginary part is $-\pi A(\omega)$. Along the imaginary axis the real part vanishes by symmetry. The reference uses direct integration of the cubic interpolant, including its endpoint slopes. Compare with `python tools/benchmark.py` from the repository root for a larger mesh and a streaming calculation.
