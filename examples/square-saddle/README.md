# The square-lattice van Hove singularity without broadening

For nearest-neighbor hopping $-t$ the square-lattice dispersion is $E_{\mathbf k}=-2t(\cos k_x+\cos k_y)$ and the half-bandwidth is $D=4t$. The saddle points at $(\pi,0)$ and $(0,\pi)$ produce a logarithmic divergence of the DOS at the band center. A change of integration variables permits direct evaluation near the singularity without introducing lifetime broadening.

![The zero-energy contour crosses itself at each saddle. Each decade closer to zero adds about 0.467 to the dimensionless DOS.](../../docs/figures/square-saddle.png)

The white contour denotes $E=0$ in the repeated-zone scheme and the gold dots indicate the saddle points. The right panel compares numerical integration (points) with the leading logarithmic asymptote (line) as $|E|$ decreases.

The input specifies $x=|E|/D$ with $0<x<1$ and the number of integration intervals. In the rotated coordinates $u=(k_x+k_y)/2$, $v=(k_x-k_y)/2$ the dispersion factorizes, $E_{\mathbf k}/D=-\cos u\cos v$. Periodicity permits independent averages of the absolute cosines over $u,v$ modulo $\pi$. Each factor has density $2/(\pi\sqrt{1-s^2})$ on $(0,1)$. Dividing the product distribution equally between the two energy signs gives

$$
D\rho(E)=\frac{2}{\pi^2}\int_x^1
\frac{ds}{\sqrt{(s-x)(1-s)}\sqrt{(s+x)(1+s)}} .
$$

At fixed $x$, `Band` represents the integrand as a function of $s$, with exponents $-1/2$ at both limits. Its zeroth moment yields the DOS at that energy. The mesh in $\log s$ is denser near both limits. Doubling the number of intervals at fixed $x$ tests the interpolation of the rapidly varying prefactor near the lower limit.

The columns give $x$, the dimensionless DOS per site and spin, and its leading logarithm. The reference uses the complete elliptic integral $K$ with **parameter** $1-x^2$:

$$
D\rho(E)=\frac{2}{\pi^2}K(1-x^2)
\sim\frac{2}{\pi^2}\log\frac{4}{x}.
$$

At $x=10^{-8}$ the DOS is $4.01373232/D$. At $x=0$ the integrand behaves as $1/s$ at the lower limit. The resulting logarithmic singularity in energy is integrable and carries no discrete weight. The inverse-square-root factors pertain to the auxiliary variable $s$.
