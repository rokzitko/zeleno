# Normal and anomalous subgap sum rules

In the full Nambu basis $(d_\uparrow,d_\downarrow,d_\uparrow^\dagger,d_\downarrow^\dagger)^T$ we consider a model with energy-independent coherence factors. The input specifies the positive host edges $a,b$, the bound-state energy $e$ and the fraction $w$ of the positive-energy projector carried by the discrete state. The projectors are defined by

$$
Q=\begin{pmatrix}
0&D \\
D^T&0
\end{pmatrix},\qquad
D=\begin{pmatrix}
0&1 \\
-1&0
\end{pmatrix},\qquad P_\pm=(I\pm Q)/2 .
$$

The positive-energy spectrum consists of a pole with residue $wP_+$ and a constant density $(1-w)P_+/(b-a)$. Particle-hole exchange gives $P_-$ on the negative side. Both projectors are positive semidefinite although the anomalous entries change sign. The frequency integral of the spectral matrix is the identity.

![The normal weights add, whereas the anomalous weights cancel between the two energy signs. The arrow labels give the signed residues.](../../docs/figures/matrix-subgap.png)

The first row gives the diagonal subgap weight 0.2, the positive anomalous line and continuum weights 0.1 and 0.4, their occupied counterpart $-0.5$ and the imaginary part of the positive line after a gauge rotation by $\pi/2$. Merely reflecting energies would violate the anomalous sum rule.

Translating the positive-energy pole to zero before generating its partner gives a single residue $wI$ after summation. The second row gives the pole count, broadened diagonal height $w/(0.1\pi)$, diagonal host weight and the real and imaginary parts of the combined anomalous residue. The crossing is imposed at fixed coherence factors; the gap is not determined self-consistently.
