# Retarded Green's function of an asymmetric band

The input specifies the three vertices of a normalized triangular spectral density. The real-axis boundary value of the retarded Green's function follows from the spectral representation with the infinitesimal imaginary part taken to zero analytically:

$$
G^R(\omega)=\mathcal P\int\frac{A(E)}{\omega-E}\thinspace dE-i\pi A(\omega).
$$

The columns give the frequency, density, and real and imaginary parts of $G^R$. Outside the band the imaginary part vanishes, whereas the real part decays as $1/\omega$ at large $|\omega|$. The DOS is maximal at zero, but the asymmetry shifts the zero of the real part away from the maximum: $G^R(0)=-(2/3)\log 2-2\pi i/3$.

![Asymmetric spectral density and both retarded components](../../docs/figures/retarded.png)

Integration by parts on each linear segment gives an independent check. With $h(x)=x\log|x|$ and $h(0)=0$ the real part is $[2h(\omega+1)-3h(\omega)+h(\omega-2)]/3$. The finite limits at both edges follow from the vanishing of the density there. A discontinuous cutoff at a nonzero density would give a logarithmic divergence. Discrete bound states contribute separate pole terms.
