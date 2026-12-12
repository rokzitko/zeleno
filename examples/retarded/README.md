# From a spectral density to the complex retarded function

What does an asymmetric band contribute outside its support? Read the three vertices of a normalized triangular density. A real argument requests the retarded boundary value. No numerical linewidth is needed:

$$
G^R(\omega)=\mathcal P\int\frac{A(E)}{\omega-E}\thinspace dE-i\pi A(\omega).
$$

The columns give frequency, density, dispersive and absorptive parts. The imaginary part vanishes beyond the band but the real part persists and approaches $1/\omega$. The density is largest at zero, where the real part is **not** zero: $G^R(0)=-(2/3)\log 2-2\pi i/3$.

![Asymmetric spectral density and both retarded components](../../docs/figures/retarded.png)

For an independent check, integrate by parts on each straight segment. With $h(x)=x\log|x|$ and $h(0)=0$ the real part is $[2h(\omega+1)-3h(\omega)+h(\omega-2)]/3$. The finite limits at both edges depend on the density going to zero there. A hard cutoff through a nonzero density would instead produce a logarithmic divergence. Discrete bound states need explicit residues.
