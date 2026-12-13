# Signature of the Lieb flat band in imaginary time

At half filling the flat band of the Lieb lattice gives a finite contribution to $-G(\beta/2)$ in the limit $T\to0$. Its spectral weight can therefore be determined without analytic continuation, even though both dispersive bands touch the flat band. The logarithmic van Hove singularities of the dispersive bands occur at finite energies.

![Lieb-lattice DOS per site and spin and imaginary-time Green's function at the midpoint. The arrow denotes the flat-band weight. The two midpoint curves differ by one sixth.](../../docs/figures/lieb-flat.png)

## Site-averaged spectral density

For nearest-neighbor hopping $t=1/(2\sqrt{2})$ and zero site energies the half-bandwidth is $D=1$. We average over the three sites of the unit cell for one spin species. The eigenvalues at momentum $\mathbf k$ are

$$
0,\qquad \pm\sqrt{(1+s)/2},\qquad s=(\cos k_x+\cos k_y)/2.
$$

The flat band contributes `Pole(0, 1/3)`. The variable $s$ has the square-lattice density $\rho_\square(s)=2K(1-s^2)/\pi^2$, with $K$ using the elliptic parameter. The Jacobian $|ds/dE|=4|E|$ gives the continuum $\rho_c(E)=4|E|\rho_\square(2E^2-1)/3$. Its total weight is $2/3$ and its second moment is $1/3$.

The positive-energy branch is split at $v=1/\sqrt{2}$, where $s=0$. On either interval of width $W$, the identity $x=|s|=2|E-v|(E+v)$ gives

$$
\log(4/x)=\log\frac{W}{|E-v|}+\log\frac{2}{W(E+v)}.
$$

Both terms multiply the finite prefactor $4E\rho_\square(x)/[3\log(4/x)]$, whose limit at $v$ is $8v/(3\pi^2)$. The elliptic integral is evaluated using the arithmetic-geometric mean, $K(1-x^2)=\pi/[2\thinspace\mathrm{AGM}(1,x)]$. The first term requires `right_log=1` below $v$ and `left_log=1` above it. The second is regular. Reflection of both contributions gives the negative-energy continuum. Doubling the number of intervals from 1024 on each segment tests interpolation accuracy at fixed saddle-point energies.

## Midpoint and lowest Matsubara frequency

Input is $T/D$. The columns give $T/D$, $-G_c(\beta/2)$, $-G(\beta/2)$ and $-\omega_0\thinspace\mathrm{Im}\thinspace G(i\omega_0)$ with $\omega_0=\pi T$. For the full measure,

$$
-G(\beta/2)=\frac16+\int_{-1}^1\frac{\rho_c(E)}{2\cosh(\beta E/2)}\thinspace dE,\qquad
-\omega_0\thinspace\mathrm{Im}\thinspace G(i\omega_0)=\frac13+
\int_{-1}^1\frac{\omega_0^2\rho_c(E)}{\omega_0^2+E^2}\thinspace dE.
$$

At $T=0.0025$ the value of $-G(\beta/2)$ is $0.1666861$, of which $0.00001944$ is due to the dispersive bands. This correction vanishes as $T^2$ since $\rho_c(E)\sim4|E|/(3\pi)$ near zero. The algebraic tails of the Matsubara kernel account for the slower convergence of the last column to $1/3$. The reference values (dots) follow from integration over $s$ for the midpoint and from the sum of the three resolvents expressed in terms of the square-lattice elliptic integral for the Matsubara result.
