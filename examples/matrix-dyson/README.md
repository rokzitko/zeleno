# A complex self-energy from one auxiliary orbital

The matrix equation-of-motion estimator contains two mixed correlators. Their adjoint relation involves complex conjugation of the frequency argument as well as Hermitian conjugation in orbital space. A quadratic three-level model illustrates the consequence for the off-diagonal self-energy.

## Elimination of the auxiliary orbital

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

![Hoppings to the auxiliary level and between the measured orbitals. The two off-diagonal self-energy entries have opposite signs on the imaginary axis.](../../docs/figures/matrix-dyson.png)

## Equation of motion and Dyson equation

For the auxiliary annihilation operator $a$, the additional term in the equation of motion of $d$ is $q=va$. Its equal-time anticommutator with $d^\dagger$ vanishes. The required correlators are

$$
F_l=v\mathcal G_{ad},\qquad F_r=\mathcal G_{da}v^\dagger,\qquad
C=v\mathcal G_{aa}v^\dagger .
$$

The block inverse identity gives $C-F_lG^{-1}F_r=vv^\dagger/z$. This result can be compared with `matrix_self_energy` and inserted into `matrix_dyson` to recover $G$. In general $F_l(z)^\dagger=F_r(z^*)$, so replacing $F_r(z)$ by the adjoint at the same complex frequency is incorrect.

The forward solve uses $(I-G_0\Sigma)G=G_0$. On this grid `diagnose_conditioning` should pass all three checks: reciprocal condition number at least $10^{-8}$, scaled residual at most $10^{-13}$ and cancellation factor at most $2^{26}$. The first two check the solve; the third checks the subtraction forming its coefficient matrix. Agreement with the three-level inverse also tests the choice of $\Sigma$.

## Expected results

| $\omega$ | Real $G_{00}$ | Imaginary $G_{00}$ | Real $\Sigma_{01}$ |
|---:|---:|---:|---:|
| 0.5 | -0.26895726 | -1.09131874 | -0.24 |
| 1 | -0.13690042 | -0.79124392 | -0.12 |
| 2 | -0.04491581 | -0.46696676 | -0.06 |
| 4 | -0.01215754 | -0.24557647 | -0.03 |

Since the off-diagonal residue is $v_0v_1^*=-0.12i$, the imaginary-axis entry is real and negative. The one-term expansion is exact, so `fit_tail` recovers this complex coefficient from all four frequencies. A displacement of the auxiliary level from zero introduces higher moments and hence a dependence on both the fit interval and the truncation order.
