# Static and dynamical contributions to a bosonic correlation function

For an oscillator of energy $\Omega=1$ we consider the displacement $X=b+b^\dagger$ and the Green's function $D(\tau)=-\langle T_\tau X(\tau)X(0)\rangle$. An independent static correlation $C=1/8$ is added to the expectation value. The commutator spectrum contains weights $+1$ at $\Omega$ and $-1$ at $-\Omega$ and is independent of $C$.

$$
D(i\nu_n)=-\frac{2\Omega}{\nu_n^2+\Omega^2}-\beta C\delta_{n0},
\qquad \nu_n=2\pi n/\beta .
$$

The printed zero mode is $-2.5$ at $\beta=4$. The table gives time, oscillator alone and total. The reference evaluates $-\cosh[\Omega(\tau-\beta/2)]/\sinh(\beta\Omega/2)$ and then subtracts $C$. Both curves are periodic and symmetric about the midpoint.

![A constant displacement of the thermal curve](../../docs/figures/oscillator.png)

Integration of the linear interpolant gives the lowest three Matsubara components. The inverse transform includes 64 frequency pairs, one zero mode and the moments $(0,2\Omega,0,2\Omega^3)$. The forward and inverse errors decrease with the time step and the inverse frequency cutoff, respectively. A commutator pole at zero energy would make the thermal kernel singular and cannot represent a static correlation.
