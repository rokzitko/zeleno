# A bath pole at a local spectral line

Can a local spectral pole and a bath pole occur at the same energy? In a scalar problem a pole of $G$ is a zero of $1/G$. In a matrix problem different directions in orbital space can have opposite behaviors at the same frequency.

## Keep the impurity subspace fixed

With Eigen enabled, build `example_matrix-coincidence` or run `python example.py`. Two impurity orbitals have hopping
$h_{01}=iJ$. Only the first couples to a bath orbital, with real amplitude $V$.
All site energies vanish. Each input row gives $J$ and $V$.

In the order (impurity 0, impurity 1, bath) the Hamiltonian and the inverse of the projected resolvent are

$$
H=\begin{pmatrix}
0 & iJ & V \\
-iJ & 0 & 0 \\
V & 0 & 0
\end{pmatrix},
\qquad G^{-1}=\begin{pmatrix}
z-V^2/z & -iJ \\
iJ & z
\end{pmatrix}.
$$

The three levels are $0$ and $\pm\sqrt{J^2+V^2}$. The zero mode has amplitudes proportional to $(0,V,-iJ)^T$. The local pole at zero has
weight $V^2/(J^2+V^2)$ in orbital 1, while $G_{00}$ vanishes there.
Inverting just $G_{00}$ would assign the weight $J^2+V^2$ to the bath:
it treats orbital 1 as part of the environment. Keeping both impurity
orbitals gives $\Delta_{00}(z)=V^2/z$ and no other bath matrix elements.

## Expected results

The program constructs the projected spectral measure from eigenvectors. Compare its inverse poles with $G_{00}=z/(z^2-J^2-V^2)$:

| $J$ | $V$ | Local $W_{11}$ | Scalar residue | Energy | Matrix $R_{00}$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.4 | 1 | 0.16 | 0 | 0.16 |
| 0.3 | 0.4 | 0.64 | 0.25 | 0 | 0.16 |
| 0.4 | 0.3 | 0.36 | 0.25 | 0 | 0.09 |

## An ambiguity of scalar data

The last two rows have identical $G_{00}$ at **all** frequencies. Yet the coupling to the external bath differs. In the first row the second impurity orbital is decoupled and the scalar and matrix assignments agree. The distinction is the physical choice of local degrees of freedom, not the numerical precision of the inversion.
