# Particle and hole partners of a singlet

An anomalous spectral weight can be negative even when a superconducting spectrum is perfectly physical. How can we remove a negative **eigenvalue** without erasing the relative sign of the particle and hole partners?

## A singlet with a known answer

With Eigen enabled, build `example_matrix-nambu` or run `python example.py`. Use the full spinor $(d_\uparrow,d_\downarrow,d_\uparrow^\dagger,d_\downarrow^\dagger)^T$. The input gives $\xi=0.6$, real gap $\Delta=0.8$ and spurious mass $\epsilon=0.08$. The Bogoliubov–de Gennes Hamiltonian is

$$
H=\begin{pmatrix}
\xi I_2 & D \\
D^T & -\xi I_2
\end{pmatrix},
\qquad D=\Delta\begin{pmatrix}
0 & 1 \\
-1 & 0
\end{pmatrix}.
$$

Since $H^2=E^2I_4$ with $E=\sqrt{\xi^2+\Delta^2}=1$, the exact residues at $\pm E$ are $P_\pm=(I_4\pm H/E)/2$. Replace them by $B_-=P_- -\epsilon P_+$ and $B_+=1.04P_+$. The first now has two negative eigenvalues.

## Expected results

The fit requires $W_++W_-=I_4$, positive semidefinite weights and reflection with particle and hole blocks exchanged and transposed. With equal errors, normalization alone would give $W_+=(I_4+B_+-B_-)/2=1.06P_+$. Positivity of the partner requires $W_+\preceq I_4$, so the fit saturates at $P_+$, which also satisfies the reflection constraint with $P_-$.

| Energy | Particle up | Hole up | Anomalous up/down |
|---:|---:|---:|---:|
| -1 | 0.2 | 0.8 | -0.4 |
| 1 | 0.8 | 0.2 | 0.4 |

## Coherence and phase

The diagonal weights are $(1\pm\xi/E)/2$. The anomalous weights $\pm\Delta/(2E)$ cancel in the total mass. Clipping individual entries would violate that sum rule. `nambu_rotate` multiplies the particle-hole block by $e^{-i\phi}$, so $\phi=\pi/2$ gives $-0.4i$ on the upper line without changing the excitation energies or the normal weights. Compare phases only after fixing the spinor convention.
