# High-frequency limit of an energy-weighted propagator

The energy-weighted local propagator enters expressions for the kinetic energy and the lattice hybridization. At high frequency its evaluation by a moment identity involves the subtraction of nearly equal terms. The present example separates this loss of precision from the dependence of the moments on the interpolation scheme.

## The represented band

The two columns of `input.dat` give energy and density in units of the half-bandwidth and its inverse.
The Steffen interpolant through these three points is $A(E)=1-2E^2+|E|^3$ for $|E|\le 1$.
It has $M_0=7/6$, $M_1=0$ and $M_2=1/5$. The weight differs from the area of the linear triangle.

Define

$$
H_k(z)=\int_{-1}^1\frac{E^k A(E)}{z-E}\thinspace dE,\qquad
H_1(z)=zG(z)-M_0=\frac{M_1}{z}+\frac{M_2}{z^2}+\cdots .
$$

At $z=10^{14}$ the difference in the middle expression is only $2\times10^{-29}$. Direct evaluation of the weighted integral with `s.weighted(z, 1)` avoids the cancellation. The last entry in the first output row is $z^2 H_1(z)$, which tends to $M_2$.

![The same three samples give different second moments under linear and cubic interpolation. The weighted integral resolves both high-frequency limits.](../../docs/figures/weighted-band.png)

## Expected results

```text
1.166666666666667   0.2                0.2
-1.019241799824745 -0.231757947936508  0.00000128
```

The second row checks $\mathrm{Im}\thinspace G(i)=3+\log 2-3\pi/2$ and the imaginary part of an eight-term expansion at $5i$.
For even $k$, $M_k=2[1/(k+1)-2/(k+3)+1/(k+4)]$; the odd moments vanish.
The final number bounds the absolute series truncation error for this interpolant. The comment line evaluates the first moment of the numerator about $0.5$: the answer is $H_1(i)-0.5G(i)$, with the original denominator $i-E$.

## Truncation and interpolation errors

The truncation bound applies to the specified interpolant. Linear interpolation of the same three points gives $M_0=1$, $M_2=1/6$. The change in the high-frequency coefficient thus reflects a change in the represented density, including its normalization.
