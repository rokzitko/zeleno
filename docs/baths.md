# Finite baths and error bounds

Two different accuracy criteria arise in constructing a finite bath. An impurity calculation may need a specified accuracy at a few Matsubara frequencies. Alternatively a chain calculation may require a given number of sites or a prescribed logarithmic energy grid. A small moment error alone does not ensure a small low-frequency error.

| Input and objective | Operation | Output |
|---|---|---|
| Positive scalar measure, specified observables | `compress` | `Compression` with bounds |
| Scalar measure, specified energy bins | `discretize` | Discrete `Spectrum` |
| Matrix measure, specified energy bins | `matrix_discretize` | Discrete `MatrixSpectrum` |
| Matrix lines, explicit couplings | `matrix_star` | `MatrixStar` |
| Matrix measure or star, block recursion | `matrix_to_chain` | `BlockChain` |

Use `<zeleno/compression.hpp>` or the scalar umbrella header, and `<zeleno/matrix_chain.hpp>` with Eigen for the matrix operations. The [scalar chain](solvers.md) uses `to_chain`. All constructions preserve the supplied normalization. For a hybridization $\Delta$ in energy units the integrated spectral weight has dimensions of energy squared; the star couplings have dimensions of energy.

## Controlling errors in selected observables

`compress(s,mesh,atol,temperature)` replaces connected pieces of a nonnegative scalar measure by their mass and centroid. `mesh` is a sequence of nonreal frequencies in either half-plane. The optional `temperature` requests a bound on $\int f(E,T)\thinspace d\mu(E)$ at $T>0$. Use an empty frequency sequence for this target alone. `atol` is a positive **absolute** tolerance applied to each requested number in the chosen units. Scale energies and weights first if the numerical magnitudes of the targets are very different.

```python
import zeleno as z

s = z.Spectrum([-1,1],[.5,.5],[z.Pole(-2,.1)])
mesh = [.3j, 1j, .7+.2j]
c = z.compress(s,mesh,1e-3,temperature=.2)
for w, bound in zip(mesh,c.bounds):
    print(w,abs(c.spectrum(w)-s(w)),bound)
print(abs(c.spectrum.occupation(.2)-s.occupation(.2)),c.occupation_bound)
```

The result contains the discrete `spectrum`, `bounds` in input frequency order and `occupation_bound` (zero if omitted). By default all existing lines are retained, combining exact degeneracies. With `preserve_poles=False` the original lines are compressed in a separate set of cells. Their centroids can lie between isolated levels. Leave this option at its default when a particular bound state must be preserved.

### Derivation

In a cell $I=[l,r]$ let $w=\int_I d\mu$, $e=\int_I E\thinspace d\mu/w$, and define $m_k=\int_I(E-e)^k\thinspace d\mu$. The replacement is $w\delta(E-e)$. Expand the resolvent with an exact remainder:

$$
\frac{1}{z-E}=\frac{1}{z-e}+\frac{E-e}{(z-e)^2}
+\frac{(E-e)^2}{(z-e)^2(z-E)}.
$$

For $d_I(z)=\min_{E\in I}|z-E|$ this gives

$$
|G_I(z)-w/(z-e)|\le
\frac{|m_1|+m_2/d_I(z)}{|z-e|^2}.
$$

The exact centroid gives $m_1=0$. The code retains the first-order term for the rounded energy, evaluating centered moments directly. With $m_1=0$ the displayed bound is at most $m_2/|\mathrm{Im}\thinspace z|^3$ and can be much smaller far from the cell. For the Fermi function, $\max |f'|=1/(4T)$ and $\max |f''|=1/(6\sqrt{3}T^2)$ give

$$
|n_I-w f(e,T)|\le \frac{|m_1|}{4T}+\frac{m_2}{12\sqrt{3}T^2}.
$$

The bounds add over cells. The algorithm bisects the cell with the largest individual contribution over all targets, using the energy midpoint for a continuum and the median index for sorted lines. Moments are evaluated in units of the cell width, combining powers of this width with the frequency or temperature denominators before restoring the units. This avoids underflow of a small variance whose contribution near a pole can be large.

An individual bound above `atol` forces refinement. Before accepting a result the code sums the nonnegative bounds of the surviving cells afresh for every target. Subtracting the large bound of a parent cell from a running total can otherwise erase the contributions of many smaller cells. `max_poles` counts retained lines and active cells; exhausting it or the available energy resolution raises an exception. The scheme need not minimize the number of lines.

These are bounds on replacing the **represented** measure by centroids, excluding quadrature error, floating-point roundoff and uncertainty in the input. They say nothing about the unsmeared density on the cut. In the [flat-band calculation](../examples/controlled-bath/) the occupation error vanishes by symmetry while the bound is positive.

## From a matrix measure to a star

For $d$ impurity orbitals let $d\mu$ be a Hermitian positive semidefinite $d\times d$ measure. Neither the total mass nor each individual residue needs full rank. `matrix_discretize(s,edges)` requires strictly increasing edges covering the continuum. It retains explicit lines and treats each connected part of a bin separately. For its midpoint $c$ compute

$$
M=\int_I d\mu,\qquad K=\int_I(E-c)\thinspace d\mu.
$$

If $M=U D^2 U^\dagger$ on its range, $U$ is $d\times r$ and $D$ is positive diagonal of size $r$. Diagonalize the centered first moment in this basis:

$$
D^{-1}U^\dagger K U D^{-1}=R\thinspace\mathrm{diag}(\xi_j)R^\dagger,
\qquad X=U D R .
$$

Assign column $x_j$ of $X$ to a line at $c+\xi_j$ with residue $x_jx_j^\dagger$. Positivity implies $(l-c)M\preceq K\preceq(r_{\rm edge}-c)M$, so the energies lie in the bin. Summing the residues and their first moments recovers $M$ and $cM+K$, even when the moments do not commute. There are at most $\mathrm{rank}(M)$ distinct new energies per cell. A single scalar centroid of the trace generally loses the matrix first moment.

`matrix_star(discrete)` factors each residue after combining exactly degenerate levels. `MatrixStar.energies` has length $N$, and `coupling` is an $N\times d$ matrix $V$ with **one row per bath state**. Equivalently, construct `MatrixStar(energies,V)` directly. With $H_b=\mathrm{diag}(E_0,\ldots,E_{N-1})$,

$$
\Delta(z)=V^\dagger(zI-H_b)^{-1}V,\qquad M_0=V^\dagger V.
$$

This fixes the conjugation of the hopping in the one-particle Hamiltonian: the bath-to-impurity block is $V^\dagger$. The star's `spectrum()` sums row outer products at each energy. Numerical ranges are determined separately for each residue or cell, retaining eigenvalues above $64d\epsilon$ times its largest absolute eigenvalue. Here $\epsilon$ is double-precision machine epsilon. Strongly ill-conditioned weights warrant checking the retained moments.

## Block Lanczos and the continued fraction

`matrix_to_chain(star)` starts from a thin singular value decomposition $V=Q_0 C$ and acts with $H_b$ on the orthonormal columns of $Q_0$. With $Q_j$ of size $N\times r_j$, the blocks are

$$
A_j=Q_j^\dagger H_b Q_j,\qquad B_j=Q_{j+1}^\dagger H_b Q_j .
$$

The code subtracts projections onto all existing blocks at least twice and factors the residual by an SVD. Rank loss decreases $r_{j+1}$; it does not introduce a disconnected channel. `BlockChain.coupling` is $C$ of size $r_0\times d$, `onsite[j]` is $A_j$, and `hopping[j]` is the **lower** block $B_j$ of size $r_{j+1}\times r_j$. These conventions also apply to the `BlockChain(coupling,onsite,hopping)` constructor.

For $L$ blocks, `chain(z)` evaluates the matrix fraction from the far end:

$$
\begin{aligned}
g_{L-1}&=(zI-A_{L-1})^{-1},\\
g_j&=(zI-A_j-B_j^\dagger g_{j+1}B_j)^{-1},\\
\Delta_L(z)&=C^\dagger g_0 C .
\end{aligned}
$$

If a trailing denominator is singular at a real frequency, the full finite resolvent may still exist. The evaluator then uses the full block Hamiltonian. `chain.spectrum()` diagonalizes this Hamiltonian; for an eigenvector with first block $u$ the residue is $C^\dagger u u^\dagger C$. `chain.truncated(L)` keeps the first $L$ **blocks**, not necessarily $Ld$ orbitals.

For a discrete input `sites=0` continues until the coupled subspace is exhausted. A positive `sites` requests exactly that many blocks. A continuum requires `sites` from 1 through 1024. It first uses positive Gaussian or double-exponential auxiliary weights, with each matrix prefactor interpolated at the same nodes in every channel. In exact arithmetic without numerical deflation the first $L$ blocks reproduce moments through order $2L-1$ of this auxiliary star. Check them against the original continuum as well. Too few independent blocks for the requested length give an error.

`rank_tol` (default $10^{-13}$) sets the threshold relative to the largest singular value of the current block. The recursion also stops if the reorthogonalized residual is this small relative to the action of the scaled Hamiltonian, measured in the three adjacent blocks. For $R=\sum_j r_j$ retained vectors, storage for reorthogonalization is $O(NR)$.

### Logarithmic energy grids

On a Wilson chain an admixture of a high-energy state in a late block is amplified at the next multiplication by $H_b$. The code forms each new block by applying the right singular vectors to the residual, then orthonormalizing its columns. It adds projection passes as the hopping falls below successive powers of $64\epsilon$ in bandwidth units.

For a chain whose row maxima in absolute value span more than four decades after centering, `spectrum()` uses Hermitian Jacobi rotations in order of decreasing coupling scale. The rotations also act on the impurity amplitudes. The convergence test for each pair uses the local energy scales. This avoids perturbing a small level by an error of order $\epsilon$ times the bandwidth in a global tridiagonal reduction. The cost is up to $O(R^3)$ per sweep. Prefer the continued fraction when only a few frequencies are needed.

Check the result at the innermost retained scale against the **discretized** star. For `logarithmic_grid(1,2,n)` a useful probe is $z=i2^{-n-1}$. A small error in the total weight does not test this scale: the innermost shell of a flat band has exponentially little weight but an order-one contribution to the resolvent there. Check weak channels separately when varying `rank_tol` or truncating the chain.

### Symmetry checks

An orbital rotation $U$ changes the impurity response to $U^\dagger\Delta U$. It need not transform every Lanczos block by the same $U$: each block has its own basis freedom. Compare moments or the reconstructed function. For a particle-hole symmetric Nambu bath use reflection-paired bins, partners of equal weight in the appropriate exchanged basis, and the same truncation for symmetry partners. A severe rank cutoff can split numerically near-degenerate directions. Compare the reconstructed spectrum with its `particle_hole()` transform. The [two-orbital bath](../examples/matrix-block-chain/) gives explicit noncommuting residues, a rectangular hopping and an independent formula for the truncated response.
