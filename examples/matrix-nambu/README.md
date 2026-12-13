# Particle and hole partners of a singlet

In a singlet superconductor the anomalous spectral weights of particle and hole excitations have opposite signs. Positivity constrains the eigenvalues of the full spectral matrix and is compatible with this sign change. The example illustrates the distinction in a constrained fit to the pole residues.

## Singlet projectors

In the full spinor basis $(d_\uparrow,d_\downarrow,d_\uparrow^\dagger,d_\downarrow^\dagger)^T$ the input specifies $\xi=0.6$, a real gap $\Delta=0.8$ and a spurious weight $\epsilon=0.08$. The Bogoliubov–de Gennes Hamiltonian is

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

Since $H^2=E^2I_4$ with $E=\sqrt{\xi^2+\Delta^2}=1$, the exact residues at $\pm E$ are $P_\pm=(I_4\pm H/E)/2$. The perturbed input matrices are $B_-=P_- -\epsilon P_+$ and $B_+=1.04P_+$. The former has two negative eigenvalues.

## Expected results

The fit requires $W_++W_-=I_4$, positive semidefinite weights and reflection with particle and hole blocks exchanged and transposed. With equal errors, normalization alone would give $W_+=(I_4+B_+-B_-)/2=1.06P_+$. Positivity of the partner requires $W_+\preceq I_4$, so the fit saturates at $P_+$, which also satisfies the reflection constraint with $P_-$.

| Energy | Particle up | Hole up | Anomalous up/down |
|---:|---:|---:|---:|
| -1 | 0.2 | 0.8 | -0.4 |
| 1 | 0.8 | 0.2 | 0.4 |

![The two Nambu residues and their sum in the particle and hole basis. The anomalous blocks cancel, leaving the identity.](../../docs/figures/matrix-nambu.png)

## Coherence and phase

The diagonal weights are $(1\pm\xi/E)/2$. The anomalous weights $\pm\Delta/(2E)$ cancel in the zeroth moment. Clipping individual entries would violate that sum rule. `nambu_rotate` multiplies the particle-hole block by $e^{-i\phi}$, so $\phi=\pi/2$ gives $-0.4i$ on the upper line without changing the excitation energies or the normal weights. A comparison of phases requires a common spinor convention.
