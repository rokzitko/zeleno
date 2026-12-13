# The square-lattice van Hove singularity without broadening

For nearest-neighbor hopping $-t$, $E_{\mathbf k}=-2t(\cos k_x+\cos k_y)$ and the half-bandwidth is $D=4t$. The saddle points at $(\pi,0)$ and $(0,\pi)$ give an infinite density at the band center. How close can we get without introducing a lifetime?

![The zero-energy contour crosses itself at each saddle. Each decade closer to zero adds about 0.467 to the dimensionless DOS.](../../docs/figures/square-saddle.png)

The white contour is $E=0$ in a repeated zone. The gold dots mark saddles. Moving right in the DOS plot means approaching zero energy. The points are numerical integrals and the line is the leading logarithm.

Set $x=|E|/D$. The input gives $0<x<1$ and the number of integration panels. Rotate to $u=(k_x+k_y)/2$, $v=(k_x-k_y)/2$ so that $E_{\mathbf k}/D=-\cos u\cos v$. For the absolute values, periodicity allows independent averages over $u,v$ modulo $\pi$. Each absolute cosine has density $2/(\pi\sqrt{1-s^2})$ on $(0,1)$. The product distribution, divided equally between the two signs, gives

$$
D\rho(E)=\frac{2}{\pi^2}\int_x^1
\frac{ds}{\sqrt{(s-x)(1-s)}\sqrt{(s+x)(1+s)}} .
$$

For each probe, `Band` represents the integrand in **$s$**, with powers $-1/2$ at both ends. Its zeroth moment gives one DOS value. The mesh clusters points at both ends in $\log s$. The smooth prefactor can vary rapidly at the lower end; double the panel count at fixed $x$ to check interpolation.

The columns give $x$, the dimensionless DOS per site and spin, and its leading logarithm. The reference uses the complete elliptic integral $K$ with **parameter** $1-x^2$:

$$
D\rho(E)=\frac{2}{\pi^2}K(1-x^2)
\sim\frac{2}{\pi^2}\log\frac{4}{x}.
$$

At $x=10^{-8}$ the density is $4.01373232/D$. At $x=0$ the lower factors combine to give $1/s$ and the integral diverges. The **energy integral** over a shrinking interval about zero still tends to zero. There is no delta function. This reduction evaluates the bare DOS pointwise; it does not turn a logarithm into a power law in energy.
