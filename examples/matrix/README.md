# Off-diagonal violation of causality

Positivity of the diagonal spectral densities in a given basis is necessary but insufficient for a causal fermionic Green's function. A noisy off-diagonal matrix element can produce negative spectral weight in a coherent superposition of the two orbitals.

## Positivity in orbital space

Each input row contains the real and imaginary parts of two consecutive entries of $G^R$. The spectral matrix at the specified frequency is $A=\Gamma/\pi$, with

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

![The white contour encloses superpositions with negative damping. At equal orbital amplitudes the most negative value occurs at a relative phase of one quarter turn.](../../docs/figures/matrix.png)

The map parametrizes the orbital as $v=(\cos(\theta/2),e^{i\phi}\sin(\theta/2))^T$. Here $v^\dagger\Gamma v=1-2\sin\theta\sin\phi$. At $\theta=\pi/2$ the phase alone selects either eigenchannel.

## Expected results

The two eigenvalues before correction are $1\pm2$. `project_damping` holds the Hermitian part of $G^R$ fixed and projects the damping eigenvalues onto the nonnegative axis.

| Minimum before | Frobenius norm of change | Lower after | Upper after |
|---:|---:|---:|---:|
| -1 | 1 | 0 | 3 |

## Change in the spectral trace

The projection removes the negative eigenvalue and leaves the orthogonal channel invariant. The trace of the damping increases from two to three. Although this gives the nearest positive semidefinite matrix in Frobenius norm at the specified frequency, it imposes neither a global sum rule nor a dispersion relation. Both conditions can be incorporated by fitting the spectral measure and recomputing the propagator.
