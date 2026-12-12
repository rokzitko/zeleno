# Energy weighting without catastrophic cancellation

An energy-weighted local propagator enters the kinetic energy and the lattice hybridization. It can be many orders of magnitude smaller than the terms in the familiar moment identity. This example separates loss of significant digits from a change of interpolation.

## The represented band

Run `python example.py` or compile `example.cpp`. `input.dat` gives energy and density in units of the half-bandwidth.
The Steffen interpolant through these three points is $A(E)=1-2E^2+|E|^3$ for $|E|\le 1$.
It has $M_0=7/6$, $M_1=0$ and $M_2=1/5$. The weight differs from the area of the linear triangle.

Define

$$
H_k(z)=\int_{-1}^1\frac{E^k A(E)}{z-E}\thinspace dE,\qquad
H_1(z)=zG(z)-M_0=\frac{M_1}{z}+\frac{M_2}{z^2}+\cdots .
$$

The middle expression subtracts nearly equal numbers. At $z=10^{14}$
the difference is only $2\times10^{-29}$. Instead use `s.weighted(z, 1)`.
The last entry in the first output row is $z^2 H_1(z)$, which tends to $M_2$.

## Expected results

```text
1.166666666666667   0.2                0.2
-1.019241799824745 -0.231757947936508  0.00000128
```

The second row checks $\mathrm{Im}\thinspace G(i)=3+\log 2-3\pi/2$ and the imaginary part of an eight-term expansion at $5i$.
For even $k$, $M_k=2[1/(k+1)-2/(k+3)+1/(k+4)]$; the odd moments vanish.
The final number bounds the absolute series truncation error for this interpolant. The comment line evaluates the first moment of the numerator about $0.5$: the answer is $H_1(i)-0.5G(i)$, with the original denominator $i-E$.

## What is controlled?

The expansion bound concerns the represented band. It cannot cover the change of model on replacing the Steffen curve by straight lines: that gives $M_0=1$, $M_2=1/6$ on exactly the same three points. Check the normalization after selecting an interpolant, before interpreting a change in a high-frequency coefficient as a physical effect.
