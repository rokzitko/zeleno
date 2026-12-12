# Recovering a degenerate bath from an impurity spectrum

How many independent bath channels couple to the impurity at a given energy? Counting distinct spectral peaks gives the wrong answer for degenerate levels. Even searching for sign changes of a determinant can miss an entire excitation.

## Project first, then invert

With Eigen enabled, build `example_matrix-poles` or run `python example.py`. Two impurity orbitals couple to four bath
orbitals. Each row gives one bath energy $e_j$ and a complex two-component hopping vector $v_j$.
Diagonalize the six-orbital Hamiltonian, keeping just the two impurity components of
each eigenvector to construct the local spectral measure. If $u_k$ is that projection and $\lambda_k$ the eigenenergy, $G(z)=\sum_k u_k u_k^\dagger/(z-\lambda_k)$ and $\sum_k u_k u_k^\dagger=I_2$. Do not renormalize the projected vectors. Their norms measure how much of each state is local.

Eliminating the bath orbitals directly gives the independent reference

$$
\Delta(z)=\sum_{j=1}^4\frac{v_j v_j^\dagger}{z-e_j}.
$$

At $0.17$ the two hopping vectors are linearly independent. Their outer products add
to one rank-two residue. Both eigenvalues of the local Green function vanish there;
the determinant has the same sign on either side.

## Expected results

The input orders the components as real and imaginary parts of $v_0$, then of $v_1$. Each off-diagonal product is $v_0 v_1^*$; conjugating the other factor would reverse the printed sign.

| Energy | Rank | $R_{00}$ | Imaginary part of $R_{01}$ | $R_{11}$ |
|---:|---:|---:|---:|---:|
| -0.80 | 1 | 0.09 | -0.06 | 0.04 |
| 0.17 | 2 | 0.0433 | -0.0023 | 0.0986 |
| 1.30 | 1 | 0.0529 | -0.0759 | 0.1089 |

## Which channels belong to the bath?

As an alternative physical partition, suppose the **second input row** is a known auxiliary pole of the self-energy. The same local $G$ now describes a smaller explicit bath. `separate_matrix_bath_poles` matches energies within $10^{-12}$ and subtracts that outer product from the residue of $-G^{-1}$. The remainder at $0.17$ is the third row's rank-one matrix with trace $0.17^2+0.19^2=0.065$. Only independent information about the self-energy licenses this subtraction. A unitary change of basis within a degenerate bath leaves the original summed residue unchanged.
