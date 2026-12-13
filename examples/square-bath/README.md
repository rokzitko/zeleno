# Suppression of the hybridization at a van Hove singularity

In single-site DMFT the hybridization function $\Delta$ describes the coupling of the impurity to the rest of the lattice. On the half-filled square lattice its spectral density vanishes at the Fermi level, where the local DOS diverges. This effect is already present at $U=0$. We assume nearest-neighbor hopping, $D=4t=1$, zero site energy and one state per spin.

![Square-lattice DOS, hybridization strength and real part of the local Green's function near half filling.](../../docs/figures/square-bath.png)

In the first two panels $|\omega|$ decreases from left to right. The third panel shows the discontinuity at $\omega=0$ as a function of signed frequency. The curves are obtained by spectral integration and the points from the analytic lattice Green's function at nonzero frequencies.

## Singular and regular contributions to the DOS

With $x=|E|/D$ the DOS can be written as $D\rho(E)=F(x)\log(4/x)$. In the parameter convention for the complete elliptic integral $K$,

$$
F(x)=\frac{2K(1-x^2)}{\pi^2\log(4/x)}
=\frac{1}{\pi\thinspace\mathrm{AGM}(1,x)\log(4/x)},\qquad F(0)=\frac{2}{\pi^2}.
$$

Here AGM denotes the arithmetic-geometric mean. The positive-energy branch is the sum of two contributions, $F(x)\log(1/x)$ and $F(x)\log 4$. The second term accounts for the entire DOS at the outer edge, $\rho(D)=1/(\pi D)$, since the first vanishes there. The negative-energy branch follows by reflection.

Only $F(x)$ is interpolated, on 2048 cosine-spaced intervals per half-band. Halving the number of intervals provides a convergence test. The moments reported in the comment line can be compared with $M_0=1$ and $M_2=4t^2=1/4$. The second moment counts the four two-step hopping paths that return to the initial site.

## Hybridization function

The input is $\omega/D$. Output columns are $\omega/D$, $D\rho(\omega)$, $D\thinspace\mathrm{Re}\thinspace G^R(\omega)$ and $-\mathrm{Im}\thinspace\Delta^R(\omega)/D$. On the real axis at $U=0$,

$$
\Delta^R(\omega)=\omega-1/G^R(\omega),\qquad
-\mathrm{Im}\thinspace\Delta^R(\omega)=\frac{\pi\rho(\omega)}{|G^R(\omega)|^2}.
$$

An independent expression follows by continuing the square-lattice resolvent $2K(D^2/z^2)/(\pi z)$ to the real axis from the upper half-plane. For $0<x=|\omega|/D<1$,

$$
D G^R(\omega)=\frac{2}{\pi}\left[\mathrm{sgn}(\omega)K(x^2)-i K(1-x^2)\right].
$$

The real part of $DG^R$ tends to $\pm1$ as $\omega\to0^\pm$. The logarithmic divergence of the imaginary part implies that the hybridization strength vanishes as $\pi D/[2\log(4/x)]$. At $x=10^{-8}$ the DOS is $4.01373/D$ and the hybridization strength is $0.07881D$. Cutting off the divergence of the DOS at a finite height would introduce a spurious residual hybridization at the Fermi level.
