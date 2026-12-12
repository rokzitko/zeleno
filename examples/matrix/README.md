# Off-diagonal violation of causality

Two orbitals each have positive diagonal spectral weight at a given frequency. Can their coherent superposition have negative weight? It must not for a canonical equilibrium fermion, but a noisy off-diagonal entry can violate this condition.

## Test all orbital combinations

With Eigen enabled, build `example_matrix` or run `python example.py`. Each row contains real and imaginary parts of two consecutive entries of $G^R$. The spectral matrix at this frequency is $A=\Gamma/\pi$, with

$$
G^R=\begin{pmatrix}
-i & 2 \\
-2 & -i
\end{pmatrix},\qquad
\Gamma=-\frac{G^R-G^{R\dagger}}{2i}
=\begin{pmatrix}
1 & 2i \\
-2i & 1
\end{pmatrix}.
$$

For a normalized orbital $v$ the damping is $v^\dagger\Gamma v$. Taking the elementwise imaginary part would miss the **real antisymmetric** contribution completely. In fact $v=(1,i)^T/\sqrt2$ gives $-1$. Equivalently, the positivity bound $|\Gamma_{01}|^2\le\Gamma_{00}\Gamma_{11}$ fails by a factor of four.

## Expected results

The two eigenvalues before correction are $1\pm2$. `project_damping` holds the Hermitian part of $G^R$ fixed and projects the damping eigenvalues onto the nonnegative axis.

| Minimum before | Frobenius norm of change | Lower after | Upper after |
|---:|---:|---:|---:|
| -1 | 1 | 0 | 3 |

## What did the projection cost?

The change removes the negative channel, leaving its orthogonal partner intact. The trace of the damping increases from two to three: the operation does not conserve even the local trace at this frequency. It is the nearest allowed matrix in Frobenius norm at one point. To impose normalization and dispersion across a spectrum, fit the spectral measure and recompute the propagator instead.
