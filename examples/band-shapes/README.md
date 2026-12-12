# What the imaginary axis reveals about a band

Three particle-hole symmetric bands have the same support, total mass and filling. Can the local Green function still distinguish them? Compare a semicircle, a one-dimensional nearest-neighbor chain and a flat band. Set the half-bandwidth to one and measure energies from the center.

## One integral, three densities

Run `python example.py` or compile `example.cpp`. The input lists positive $\omega$, **not** Matsubara indices. For even $\rho$ the real part vanishes and the measured quantity is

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

Use the analytic chain function rather than sampling its divergent endpoint. The box is represented exactly by two knots in `hilbert`. The C++ check also tests the sign of `band_root` below the lower edge: the square root must approach $z$, including on the negative axis.

## Expected results

| $\omega$ | Semicircle | Chain | Box |
|---:|---:|---:|---:|
| 0.25 | 1.56155281 | 0.97014250 | 1.32581766 |
| 1 | 0.82842712 | 0.70710678 | 0.78539816 |
| 4 | 0.24621125 | 0.24253563 | 0.24497866 |

## Low and high frequencies

As $\omega\to0^+$ the kernel samples $\pi\rho(0)$, giving $2,1,\pi/2$. The chain places more weight near the edges and less near zero. At large $\omega$ all three approach $1/\omega$ from below. The first difference is $-M_2/\omega^3$, with $M_2=1/4,1/2,1/3$ respectively. Try $\omega=20$ and compare $\omega^2(1-\omega Y)$ with these moments.
