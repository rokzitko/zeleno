# Rank loss in a two-orbital bath

Take $A=aa^\dagger$, $B=bb^\dagger$ with $a=(1,-i)^T$, $b=(1,1)^T$. The continuum interpolates linearly from $A$ at $-1$ to $B$ at $+1$. There is also a line with residue $A$ at energy 2. Although both endpoint matrices have rank one, the integrated continuum has rank two. The residues do not commute.

The two linear ramps have unit area and centroids $-1/3$ and $1/3$. With a single bin the exact matrix moment conditions are solved by

$$
\Delta_{\rm star}(z)=\frac{A}{z+1/3}+\frac{B}{z-1/3}+\frac{A}{z-2}.
$$

The three bath states couple through only two independent columns. After the first Lanczos block just one direction remains, so the hopping to the next block has size $1\times2$. The full chain gives the displayed rational function, independently of the phases of its basis vectors.

Truncation after the first block preserves $M_0=2A+B$ and $M_1=5A/3+B/3$. Equivalently, the two states in the $a$ channel become a single state at their mean energy $5/6$ with residue $2A$. The $b$ channel is unchanged. For the reference table take the 00 element, where $A_{00}=B_{00}=1$.

The columns give the input $\omega>0$, real and imaginary parts of the full $\Delta_{00}(i\omega)$ and its imaginary part after truncation. The sample test compares the chain with the **discretized** measure; the initial binning itself approximates the continuum.

The joint test uses the first three moments of the star, since discretization changes $M_2$. Although the diagonal entries coincide, interchanging the orbitals changes $A_{01}=i$ to $-i$. The intentionally incorrect exchange symmetry must fail `matrix_check_symmetry`.

![The two ramps and their centroids (dashed). The frequency curves also include the isolated line at energy 2. Symbols give the tabulated values.](../../docs/figures/matrix-block-chain.png)
