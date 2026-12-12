# Recovering a degenerate bath from an impurity spectrum

Install with Eigen and run `python example.py`. Two impurity orbitals couple to four bath
orbitals. Each row gives one bath energy $e_j$ and a complex two-component hopping vector $v_j$.
Diagonalize the six-orbital Hamiltonian, keeping just the two impurity components of
each eigenvector to construct the local spectral measure.

Eliminating the bath orbitals directly gives the independent reference

$$
\Delta(z)=\sum_{j=1}^4\frac{v_j v_j^\dagger}{z-e_j}.
$$

At $0.17$ the two hopping vectors are linearly independent. Their outer products add
to one rank-two residue. Both eigenvalues of the local Green function vanish there;
the determinant has the same sign on either side.
