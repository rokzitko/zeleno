# Why does the square-lattice bath vanish where the DOS diverges?

In single-site DMFT the impurity is coupled to the rest of the lattice through a hybridization function $\Delta$. Even for **noninteracting** electrons this bath can look quite different from the density of states of the original lattice. Consider the half-filled nearest-neighbor square lattice with $D=4t=1$, zero site energy and one state per spin.

![The DOS grows as the bath damping falls. The real part of the local propagator has a step at zero.](../../docs/figures/square-bath.png)

The first two panels approach the saddle from left to right. The third uses signed frequency. Curves use the energy-domain measure; dots use the analytic lattice Green function. The points nearest zero on the right are at nonzero frequencies.

## Put the saddle in the measure

For $x=|E|/D$ write $D\rho(E)=F(x)\log(4/x)$. With the elliptic **parameter** convention,

$$
F(x)=\frac{2K(1-x^2)}{\pi^2\log(4/x)}
=\frac{1}{\pi\thinspace\mathrm{AGM}(1,x)\log(4/x)},\qquad F(0)=\frac{2}{\pi^2}.
$$

Here AGM is the common limit of the arithmetic and geometric means, iterated in parallel. The two positive-energy bands represent $F(x)\log(1/x)$ and $F(x)\log 4$. Reflect both about zero. The second term is essential: the logarithmic factor in the first vanishes at the outer edge, where the DOS is actually $1/(\pi D)$.

Only the finite prefactor is interpolated, on 2048 cosine-spaced panels per half. Check convergence by halving this count. The moments in the comment line should be $M_0=1$ and $M_2=4t^2=1/4$, the latter from the four ways to hop out and back.

## Invert the local propagator

The input is $\omega/D$. Output columns are $\omega/D$, $D\rho(\omega)$, $D\thinspace\mathrm{Re}\thinspace G^R(\omega)$ and $-\mathrm{Im}\thinspace\Delta^R(\omega)/D$. On the real axis at $U=0$,

$$
\Delta^R(\omega)=\omega-1/G^R(\omega),\qquad
-\mathrm{Im}\thinspace\Delta^R(\omega)=\frac{\pi\rho(\omega)}{|G^R(\omega)|^2}.
$$

For the independent reference, continue the square-lattice resolvent $2K(D^2/z^2)/(\pi z)$ to the upper rim. With $x=|\omega|/D$ inside the band,

$$
D G^R(\omega)=\frac{2}{\pi}\left[\mathrm{sgn}(\omega)K(x^2)-i K(1-x^2)\right].
$$

The one-sided limits of $D\thinspace\mathrm{Re}\thinspace G^R$ are $-1$ and $+1$. The imaginary part diverges, so the damping vanishes as $\pi D/[2\log(4/x)]$. At $x=10^{-8}$ the DOS is $4.01373/D$ and the damping is only $0.07881D$. A finite cap on the input peak would leave a spurious residual damping. The calculation uses no broadening and no interacting self-energy.
