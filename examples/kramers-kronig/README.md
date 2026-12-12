# Kramers–Kronig at an interior knot

Suppose a real-frequency solver supplies only the absorptive part of a response. Can the dispersive part at the **peak** be nonzero? Here the peak sits exactly on a mesh point, where a direct sum over $1/E$ would require dividing by zero.

## Which sign goes into the integral?

Run `python example.py` or compile `example.cpp`. The columns of `input.dat` are $E$ and the signed $\mathrm{Im}\thinspace G^R$, not $A$. With zero static term, the retarded convention gives

$$
\mathrm{Re}\thinspace G^R(0)
=\frac{1}{\pi}\mathrm{PV}\int\frac{\mathrm{Im}\thinspace G^R(E)}{E}\thinspace dE
=-\mathrm{PV}\int_{-1}^{2}\frac{A(E)}{E}\thinspace dE .
$$

Linear interpolation gives $A=1+E$ on the left and $A=1-E/2$ on the right, with zero density outside. Its area is $3/2$; this example specifies a response and does not impose unit fermion normalization.

## Expected result

Exclude $(-\epsilon,\epsilon)$ symmetrically. The contributions to the **last integral before the minus sign** are

$$
I_-=\log\epsilon+1-\epsilon,\qquad
I_+=\log 2-\log\epsilon-1+\epsilon/2.
$$

Thus the single output is $-\log 2=-0.6931471805599453$. The divergent logarithms cancel before the limit is taken. Skipping the central sample in a discrete quadrature does not implement this cancellation.

## Physical interpretation

The positive-energy wing extends twice as far as the negative-energy wing. Its contribution to $G(0)$ is negative and wins even though the maximum of $A$ is at zero. Change the right endpoint from 2 to 1: the restored reflection symmetry makes the result zero. If the measured response has a real constant at infinity, add it with `constant`; absorption alone cannot determine it.
