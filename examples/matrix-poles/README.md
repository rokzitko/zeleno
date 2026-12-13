# Recovering a degenerate bath from an impurity spectrum

The number of independent bath channels coupled to an impurity at a given energy is the rank of the corresponding hybridization residue. A degenerate level may contribute several channels at a single energy. An even number of simultaneous zero crossings need not change the sign of the determinant of the local Green's function.

## Projection onto the impurity subspace

Two impurity orbitals couple to four bath orbitals. Each row specifies a bath energy $e_j$ and a complex two-component hopping vector $v_j$. Diagonalization of the six-orbital Hamiltonian gives eigenenergies $\lambda_k$. If $u_k$ denotes the projection of eigenvector $k$ onto the two impurity orbitals, then $G(z)=\sum_k u_k u_k^\dagger/(z-\lambda_k)$ and $\sum_k u_k u_k^\dagger=I_2$. The squared norm of $u_k$ is the local spectral weight of state $k$ and must be retained in the projection.

Eliminating the bath orbitals directly gives the independent reference

$$
\Delta(z)=\sum_{j=1}^4\frac{v_j v_j^\dagger}{z-e_j}.
$$

At $0.17$ the two hopping vectors are linearly independent. Their outer products add
to one rank-two residue. Both eigenvalues of the local Green's function vanish there;
the determinant has the same sign on either side.

![Both eigenvalues of the projected propagator change sign at 0.17. The determinant touches zero without changing sign.](../../docs/figures/matrix-poles.png)

## Expected results

The input orders the components as real and imaginary parts of $v_0$, then of $v_1$. Each off-diagonal product is $v_0 v_1^*$; conjugating the other factor would reverse the printed sign.

| Energy | Rank | $R_{00}$ | Imaginary part of $R_{01}$ | $R_{11}$ |
|---:|---:|---:|---:|---:|
| -0.80 | 1 | 0.09 | -0.06 | 0.04 |
| 0.17 | 2 | 0.0433 | -0.0023 | 0.0986 |
| 1.30 | 1 | 0.0529 | -0.0759 | 0.1089 |

## Separation of an auxiliary self-energy pole

An alternative partition assigns the second input row to a known auxiliary pole of the self-energy. The same local $G$ then describes a smaller explicit bath. `separate_matrix_bath_poles` matches energies within $10^{-12}$ and subtracts the corresponding outer product from the residue of $-G^{-1}$. The remainder at $0.17$ is the third row's rank-one matrix with trace $0.17^2+0.19^2=0.065$. This assignment requires independent information on the self-energy, since the total residue is invariant under unitary transformations within the degenerate bath subspace.
