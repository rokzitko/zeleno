# An oscillator and a static Bose correlation

Let $X=b+b^\dagger$ for an oscillator of energy $\Omega=1$. Use $D(\tau)=-\langle T_\tau X(\tau)X(0)\rangle$. Add an independent constant correlation $C=1/8$ to the expectation value. The commutator spectrum contains masses $+1$ at $\Omega$ and $-1$ at $-\Omega$. It cannot encode $C$.

$$
D(i\nu_n)=-\frac{2\Omega}{\nu_n^2+\Omega^2}-\beta C\delta_{n0},
\qquad \nu_n=2\pi n/\beta .
$$

The printed zero mode is $-2.5$ at $\beta=4$. The table gives time, oscillator alone and total. The reference evaluates $-\cosh[\Omega(\tau-\beta/2)]/\sinh(\beta\Omega/2)$ and then subtracts $C$. Both curves are periodic and symmetric about the midpoint.

![A constant displacement of the thermal curve](../../docs/figures/oscillator.png)

Integrating the linear interpolant tests the lowest three frequencies. The inverse uses 64 frequency pairs, one zero mode and moments $(0,2\Omega,0,2\Omega^3)$. Reducing the time step improves the forward integral; adding more frequencies improves the inverse. A zero-energy commutator pole would be singular in the thermal kernel and would not represent a static correlation.
