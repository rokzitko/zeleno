# A flat band touching two dispersive bands

Can the zero-energy line of the Lieb lattice be identified without analytic continuation? At half filling it leaves a finite imaginary-time midpoint as $T\to0$, even though the dispersive bands touch the line. Those bands have two additional, logarithmically divergent peaks.

![Lieb lattice per site and spin. The continuum peaks extend above the frame; the arrow denotes a mass. The midpoint curves differ by one sixth.](../../docs/figures/lieb-flat.png)

## A single energy-domain spectrum

Use nearest-neighbor hopping $t=1/(2\sqrt{2})$, half-bandwidth $D=1$ and zero site energies. Average over the three sites of the unit cell, for one spin. The three eigenvalues at momentum $\mathbf k$ are

$$
0,\qquad \pm\sqrt{(1+s)/2},\qquad s=(\cos k_x+\cos k_y)/2.
$$

The flat band contributes `Pole(0, 1/3)`. The variable $s$ has the square-lattice density $\rho_\square(s)=2K(1-s^2)/\pi^2$, with $K$ using the elliptic parameter. The Jacobian $|ds/dE|=4|E|$ gives the continuum $\rho_c(E)=4|E|\rho_\square(2E^2-1)/3$. Its total weight is $2/3$ and its second moment is $1/3$.

Split the positive branch at $v=1/\sqrt{2}$, where $s=0$. On either interval of width $W$, put $x=2|E-v|(E+v)$. To attach the logarithm to the correct edge use

$$
\log(4/x)=\log\frac{W}{|E-v|}+\log\frac{2}{W(E+v)}.
$$

The first term multiplies a finite prefactor $4E\rho_\square(x)/[3\log(4/x)]$ with limit $8v/(3\pi^2)$ at $v$. The second contributes a regular band with the same prefactor. The programs compute $K(1-x^2)=\pi/[2\thinspace\mathrm{AGM}(1,x)]$ by arithmetic and geometric means. Use `right_log=1` below $v$, `left_log=1` above it, then reflect the entire positive continuum. The saddle energies are fixed; the remaining interpolation error can be checked by doubling the 1024 panels per interval.

## Two ways to weigh the zero mode

Input is $T/D$. The columns give $T/D$, $-G_c(\beta/2)$, $-G(\beta/2)$ and $-\omega_0\thinspace\mathrm{Im}\thinspace G(i\omega_0)$ with $\omega_0=\pi T$. For the full measure,

$$
-G(\beta/2)=\frac16+\int_{-1}^1\frac{\rho_c(E)}{2\cosh(\beta E/2)}\thinspace dE,\qquad
-\omega_0\thinspace\mathrm{Im}\thinspace G(i\omega_0)=\frac13+
\int_{-1}^1\frac{\omega_0^2\rho_c(E)}{\omega_0^2+E^2}\thinspace dE.
$$

At $T=0.0025$ the midpoint is $0.1666861$, of which only $0.00001944$ comes from mobile states. That part falls as $T^2$ since $\rho_c(E)\sim4|E|/(3\pi)$ near zero. The last column approaches $1/3$ more slowly because the frequency kernel has longer tails. The reference integrates the midpoint in $s$ and evaluates the Matsubara resolvent directly from the three eigenvalues using the square-lattice elliptic integral. The dots show these independent values.
