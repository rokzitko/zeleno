# Downfolding a dimer and differentiating the local propagator

Let $H_{01}=i$, $H_{10}=-i$ and both site energies vanish. Write $G(z)=(zI-H)^{-1}$. Eliminating site 1 from the **denominator** gives $z-1/z$, whereas projecting the **propagator** onto site 0 gives its inverse:

$$
g(z)=G_{00}(z)=\frac{z}{z^2-1},\qquad
g'(z)=-\frac{z^2+1}{(z^2-1)^2}.
$$

The program also constructs $g$ as $z$ times the product of the two eigenstate propagators. It compares the analytic derivative of each representation with the divided difference of the other, taking two adjacent floating-point frequencies. Direct subtraction at that separation can lose every significant digit. The derivative is with respect to $z$; along the imaginary axis $dg(i\omega)/d\omega=i g'(i\omega)$.

The Hamiltonian is Hermitian and antisymmetric under transposition. Thus $G(\bar z)^\dagger=G(z)$ and $G(-z)=-G(z)^T$. These two checks distinguish the adjoint, transpose and reflection conventions in the presence of a complex hopping.

Columns: input $\omega$, $\mathrm{Im}\thinspace g(i\omega)$, $\mathrm{Re}\thinspace g'(i\omega)$ and $1/[(i\omega)^2-1]$. At $\omega=1$ the derivative vanishes.

![The maximum of the negative imaginary part occurs at the zero of the analytic derivative. Symbols mark the four input frequencies.](../../docs/figures/matrix-downfold.png)
