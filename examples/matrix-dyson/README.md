# A complex self-energy from one auxiliary orbital

A matrix equation-of-motion estimator needs two mixed correlators. Can one be replaced by the adjoint of the other? A quadratic three-level model tests the ordering without any uncertainty about an interacting solver. Use an Eigen-enabled installation and run `python example.py`, or build the CMake target `example_matrix-dyson` and run it here.

## Eliminate the third level

The two measured orbitals have Hamiltonian $h$ and couple to an auxiliary level at zero with hopping column $v$. Each input is a positive $\omega$ with $z=i\omega$.

$$
h=\begin{pmatrix}
0.2 & 0.3 \\
0.3 & -0.2
\end{pmatrix},
\quad v=\begin{pmatrix}
0.4 \\
0.3i
\end{pmatrix},\qquad
H=\begin{pmatrix}
h & v \\
v^\dagger & 0
\end{pmatrix}.
$$

Let $\mathcal G=(zI_3-H)^{-1}$ and $G=\mathcal G_{dd}$ its upper two-by-two block. Relative to $G_0=(zI_2-h)^{-1}$ the embedded self-energy is $\Sigma=vv^\dagger/z$. This is a prescribed dynamical self-energy, not an interaction approximation. If the third orbital were included in the bare system there would be no such term.

## Three checks

Denote the auxiliary annihilator by $a$. The extra term in the equation of motion of $d$ is $q=va$ with zero equal-time anticommutator with $d^\dagger$. Form

$$
F_l=v\mathcal G_{ad},\qquad F_r=\mathcal G_{da}v^\dagger,\qquad
C=v\mathcal G_{aa}v^\dagger .
$$

The block inverse identity gives $C-F_lG^{-1}F_r=vv^\dagger/z$. Compare this with `matrix_self_energy` and insert the result in `matrix_dyson` to recover $G$. In general $F_l(z)^\dagger=F_r(z^*)$, **not** $F_r(z)$.

The forward solve uses $(I-G_0\Sigma)G=G_0$. On this grid `diagnose_conditioning` should pass all three checks: reciprocal condition number at least $10^{-8}$, scaled residual at most $10^{-13}$ and cancellation factor at most $2^{26}$. The first two check the solve; the third checks the subtraction forming its coefficient matrix. Agreement with the three-level inverse also tests the choice of $\Sigma$.

## Expected results

| $\omega$ | Real $G_{00}$ | Imaginary $G_{00}$ | Real $\Sigma_{01}$ |
|---:|---:|---:|---:|
| 0.5 | -0.26895726 | -1.09131874 | -0.24 |
| 1 | -0.13690042 | -0.79124392 | -0.12 |
| 2 | -0.04491581 | -0.46696676 | -0.06 |
| 4 | -0.01215754 | -0.24557647 | -0.03 |

The off-diagonal residue is $v_0v_1^*=-0.12i$, so the imaginary-axis entry is **real and negative**. `fit_tail` recovers this complex coefficient using all four frequencies because the one-term form is exact. Moving the auxiliary level away from zero introduces higher moments; then vary the fit window as well as the number of powers.
