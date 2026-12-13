# Dependence of the imaginary-axis propagator on the band shape

A semicircular DOS, the DOS of a nearest-neighbor chain and a rectangular DOS can have identical support, normalization and filling. Their local Green's functions nevertheless differ on the imaginary axis. We set the half-bandwidth to unity and measure energies from the center of the band.

![Spectral weight near the center of the band determines the low-frequency limit. All three propagators have the same leading high-frequency term.](../../docs/figures/band-shapes.png)

## Spectral integral

The input specifies positive frequencies $\omega$ rather than Matsubara indices. For an even density $\rho$ the real part vanishes and the imaginary part is determined by

$$
Y(\omega)=-\mathrm{Im}\thinspace G(i\omega)
=2\omega\int_0^1\frac{\rho(E)}{\omega^2+E^2}\thinspace dE.
$$

The semicircle has $\rho=2\sqrt{1-E^2}/\pi$, the chain has $\rho=1/(\pi\sqrt{1-E^2})$, and the box has $\rho=1/2$. Substituting $E=\sin\theta$ in the first two integrals and integrating the constant density directly gives

$$
Y_{\rm sc}=2(\sqrt{1+\omega^2}-\omega),\qquad
Y_{\rm chain}=\frac1{\sqrt{1+\omega^2}},\qquad
Y_{\rm box}=\arctan(1/\omega).
$$

The analytic chain Green's function avoids sampling the divergent DOS at either edge. Two knots suffice to represent the rectangular DOS exactly in `hilbert`. The C++ program also checks the branch of `band_root` below the lower edge, where the square root must be negative to satisfy the asymptote $z$.

## Expected results

| $\omega$ | Semicircle | Chain | Box |
|---:|---:|---:|---:|
| 0.25 | 1.56155281 | 0.97014250 | 1.32581766 |
| 1 | 0.82842712 | 0.70710678 | 0.78539816 |
| 4 | 0.24621125 | 0.24253563 | 0.24497866 |

## Low and high frequencies

As $\omega\to0^+$ the three values of $Y$ tend to $\pi\rho(0)$, i.e., $2,1,\pi/2$, respectively. The chain has the largest spectral weight near the band edges and the smallest DOS at zero. At large $\omega$ all three functions approach $1/\omega$ from below. The leading correction $-M_2/\omega^3$ depends on the second moment, $M_2=1/4,1/2,1/3$, respectively. Thus $\omega^2(1-\omega Y)$ provides an independent estimate of $M_2$ at high frequency.
