# Squared-logarithmic singularity of the bcc density of states

For nearest-neighbor hopping on the body-centered cubic lattice the DOS diverges as the square of a logarithm at the band center. We calculate the number of states per site and spin in a symmetric interval about this singularity. The dispersion is $\epsilon_{\mathbf k}=-8t\cos(k_x/2)\cos(k_y/2)\cos(k_z/2)$, with unit cubic lattice constant and $D=8t=1$. The calculation uses the low-energy expansion for $|E|/D\le 0.01$.

![Zero-energy lines in a repeated-zone section of the bcc dispersion. The mean DOS diverges while the weight in the shrinking interval vanishes.](../../docs/figures/bcc-peak.png)

## Low-energy expansion

In a repeated-zone average, $x=|\epsilon_{\mathbf k}|/D$ is the product of three independent absolute cosines. The two energy signs are equally probable. Each factor $u$ has density $2/(\pi\sqrt{1-u^2})$ on $(0,1)$, so the Mellin transform of the product is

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

Expansion of the square in powers of $\log(1/x)$ gives three terms, represented by overlapping bands with `left_log` equal to 2, 1 and 0. Reflection and subsequent restriction to the central interval preserve the scale $D$ in the logarithms. This asymptotic DOS cannot be extrapolated to the band edges to calculate full-band moments.

## Integrated density of states near the band center

The input specifies the interval half-width $h$ in units of $D$. The output gives $h$, the density at $h$, the weight $W$ in $[-h,h)$ and the mean density $W/(2h)$. With $L=\log(8/h)$, integration of the truncated expansion gives

$$
W=\frac{4h}{\pi^3}\left[L^2+2L+2-\frac{\pi^2}{4}\right].
$$

As $h$ decreases from $0.01$ to $10^{-6}$ the mean DOS increases from $3.71$ to $18.32$, whereas the weight decreases from $0.0743$ to $0.0000366$. The vanishing limit of $W$ distinguishes this singularity from a flat band.

The reference script separately checks the approximation against the full lattice resolvent $G(z)=[2K((1-\sqrt{1-z^{-2}})/2)/\pi]^2/z$ in these units, with the elliptic parameter convention. Its expansion at infinity has even moments $[\binom{2n}{n}/4^n]^3$, as required by the three cosines. At $h=0.01$ the leading density is low by $6.56\times10^{-6}$ in relative terms; at $10^{-4}$ by $9.11\times10^{-10}$. This difference is the error of the low-energy expansion.
