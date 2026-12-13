# The squared logarithm of the body-centered cubic lattice

The nearest-neighbor bcc band has a stronger central peak than a two-dimensional saddle. How many states are in the central energy bin? Take $\epsilon_{\mathbf k}=-8t\cos(k_x/2)\cos(k_y/2)\cos(k_z/2)$, cubic lattice constant one and $D=8t=1$. Count one state per site and spin. This example uses a **low-energy expansion** for $|E|/D\le 0.01$.

## Where the second logarithm comes from

Average over a repeated zone. The magnitude $x=|\epsilon_{\mathbf k}|/D$ is a product of three independent absolute cosines, with equal probability of either energy sign. A single factor $u$ has density $2/(\pi\sqrt{1-u^2})$ on $(0,1)$, so the Mellin transform of the product is

$$
\langle x^{s-1}\rangle=
\left[\frac{\Gamma(s/2)}{\sqrt{\pi}\thinspace\Gamma((s+1)/2)}\right]^3
=\frac{8}{\pi^3s^3}\exp\left(3s\log 2-\frac{\pi^2s^2}{8}+O(s^3)\right).
$$

The residue of $x^{-s}\langle x^{s-1}\rangle$ at the triple pole $s=0$, divided by two for the energy sign, gives

$$
D\rho(E)=\frac{2}{\pi^3}\left[\log^2(8/x)-\frac{\pi^2}{4}\right]
+O\left(x^2\log^2 x\right).
$$

Expand the square in powers of $\log(1/x)$. Three overlapping bands with `left_log` equal to 2, 1 and 0 represent the displayed term exactly. Reflect and restrict to the central window. Restriction retains the original scale $D$ in the logarithms. Extending this approximation over the entire Brillouin zone would give incorrect moments.

## Bin height versus weight

The input is the bin half-width $h$ in units of $D$. Output gives $h$, the density at $h$, the integrated mass $W$ on $[-h,h)$ and the mean density $W/(2h)$. With $L=\log(8/h)$ the reference for the truncated expansion is

$$
W=\frac{4h}{\pi^3}\left[L^2+2L+2-\frac{\pi^2}{4}\right].
$$

On narrowing the bin from $0.01$ to $10^{-6}$ the mean height grows from $3.71$ to $18.32$, yet the mass falls from $0.0743$ to $0.0000366$. There is no flat band.

The reference script separately checks the approximation against the full lattice resolvent $G(z)=[2K((1-\sqrt{1-z^{-2}})/2)/\pi]^2/z$ in these units, with the elliptic parameter convention. Its expansion at infinity has even moments $[\binom{2n}{n}/4^n]^3$, as required by the three cosines. At $h=0.01$ the leading density is low by $6.56\times10^{-6}$ in relative terms; at $10^{-4}$ by $9.11\times10^{-10}$. This difference is the error of the low-energy expansion.
