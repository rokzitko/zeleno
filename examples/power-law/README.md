# Power-law singularities and pseudogaps

How much spectral weight lies near the Fermi level when the DOS diverges or vanishes there? We compare an inverse-square-root divergence, a metal with constant DOS and a square-root pseudogap. Each band contains one state per spin, with energies measured from the chemical potential:

$$
\rho_r(E)=\frac{1+r}{2D}\left|\frac{E}{D}\right|^r,\qquad
|E|<D,\qquad r>-1.
$$

The DOS vanishes outside the band. We set the half-bandwidth $D=1$ and specify the positive-energy branch by `left_power=r` and a constant prefactor $(1+r)/2$. Reflection generates the negative-energy branch. Neither branch requires a sample of the DOS at zero.

![Lorentzian broadening (dashed curves) rounds the inverse-square-root peak and fills the square-root pseudogap. The solid curves show the unbroadened DOS.](../../docs/figures/power-dos.png)

## Integrated weight and energy resolution

The exact weight within $h$ of zero is

$$
W(h)=\int_{-h}^h\rho_r(E)\thinspace dE=(h/D)^{1+r},\qquad 0<h\le D.
$$

Reducing $h$ by a factor of 100 reduces the weight by factors of 10, 100 and 1000 for $r=-1/2,0,1/2$, respectively. A pole at zero would retain its full weight. A hard gap would give exactly zero weight below a finite threshold.

By contrast, the DOS at the Fermi level measured with Lorentzian half-width $\eta$ is finite and positive in all three cases. With $y=\eta/D$ and $t=|E|/D$, the spectral representation gives

$$
D\rho_\eta(0)=-\frac{D}{\pi}\mathrm{Im}\thinspace G(i\eta)
=\frac{1+r}{\pi}\int_0^1\frac{y t^r}{t^2+y^2}\thinspace dt.
$$

For $-1<r<1$, rescaling $t=yu$ and extending the upper limit to infinity gives the leading term

$$
D\rho_\eta(0)=\frac{1+r}{2\cos(\pi r/2)}y^r+O(y).
$$

For $\eta\ll D$, reducing $\eta$ by a factor of four approximately doubles the peak height for $r=-1/2$ and halves the residual DOS for $r=1/2$. For the metal, $\rho_\eta(0)\to1/(2D)$.

![Integrated weight, broadened central DOS and the two parts of the retarded Green's function. Curves are spectral integrals and symbols are independent reference values. Only the pseudogap has a negative real part at the positive frequencies shown.](../../docs/figures/power-law.png)

## Retarded Green's function

The integral on the half-line uses $\int_0^\infty u^r/(1+u^2)\thinspace du=\pi/[2\cos(\pi r/2)]$. To restore the finite bandwidth, expand the omitted tail at $t>1$ in powers of $y^2/t^2$ and subtract it. Continuing from $w=iy$ into the upper half-plane gives

$$
D G(Dw)=(1+r)\left[
-\frac{i\pi(-iw)^r}{2\cos(\pi r/2)}
+\sum_{n=0}^\infty\frac{w^{2n+1}}{2n+1-r}\right],
\qquad 0<|w|<1,\quad -1<r<1.
$$

The power uses the principal branch. At $w=(\omega+i0^+)/D$, the series is real and $\mathrm{Im}\thinspace G^R(\omega)=-\pi\rho_r(\omega)$. For $\omega\to0^+$,

$$
\frac{\mathrm{Re}\thinspace G^R(\omega)}{\pi\rho_r(\omega)}
\longrightarrow -\tan(\pi r/2).
$$

The ratio tends to $+1$ for the divergent band and $-1$ for the pseudogap. For $r=0$ the real part comes entirely from the cutoff and starts as $\omega/D^2$. The real part is odd and the imaginary part is even.

## Input and output

Each input $x$ sets $h/D$, $\eta/D$ and $\omega/D$ in separate calculations. The output gives $r$, $x$, $W(h)$, $D\rho_\eta(0)$, $D\thinspace\mathrm{Re}\thinspace G^R(\omega)$ and $D\thinspace\mathrm{Im}\thinspace G^R(\omega)$. The last two columns are unbroadened. At $x=0.01$ the pseudogap gives $W=0.001$, $D\rho_\eta(0)=0.09652$ and $D G^R=-0.20562-0.23562i$.

`python reference.py` regenerates the table using NumPy and mpmath. It uses the exact weight and the series through $n=63$ at $w=ix$ and $w=x+i0^+$. For the tabulated exponents and $x\le1/2$ the omitted series in $DG$ has magnitude below $3\times10^{-41}$ before rounding.
