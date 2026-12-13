# Principal value at the maximum of an asymmetric spectrum

The maximum of the absorptive part of a response need not coincide with a zero of its dispersive part. In this example the maximum lies on a mesh point at $E=0$, so a direct quadrature of the dispersion relation would encounter a singular denominator.

## Retarded sign convention

The columns of `input.dat` are $E$ and the signed imaginary part $\mathrm{Im}\thinspace G^R$. In the absence of a static term the retarded dispersion relation reads

$$
\mathrm{Re}\thinspace G^R(0)
=\frac{1}{\pi}\mathrm{PV}\int\frac{\mathrm{Im}\thinspace G^R(E)}{E}\thinspace dE
=-\mathrm{PV}\int_{-1}^{2}\frac{A(E)}{E}\thinspace dE .
$$

Linear interpolation gives $A=1+E$ on the left and $A=1-E/2$ on the right, with zero density outside. Its area is $3/2$; this example specifies a response and does not impose unit fermion normalization.

## Expected result

With a symmetric exclusion interval $(-\epsilon,\epsilon)$, the two contributions to the last integral, before multiplication by the overall minus sign, are

$$
I_-=\log\epsilon+1-\epsilon,\qquad
I_+=\log 2-\log\epsilon-1+\epsilon/2.
$$

![The two sides of the excluded interval make divergent contributions of opposite sign. Their sum has a finite limit.](../../docs/figures/kramers-kronig.png)

The result is $-\log 2=-0.6931471805599453$. The divergent logarithms cancel before the limit $\epsilon\to0$ is taken. Omitting the central sample from a discrete sum does not in general implement this principal value.

## Physical interpretation

The positive-energy branch extends twice as far as the negative-energy branch and gives the larger contribution in magnitude, so $\mathrm{Re}\thinspace G^R(0)<0$. Moving the upper edge from 2 to 1 restores reflection symmetry and hence a zero real part. A real constant at infinity is independent of the absorptive part and must be specified separately through `constant`.
