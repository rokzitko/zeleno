# Particle and hole partners of a singlet

Use the full spinor $(d_\uparrow,d_\downarrow,d_\uparrow^\dagger,d_\downarrow^\dagger)^T$ and real singlet gap $\Delta$. The input gives $\xi$, $\Delta$ and a spurious negative weight. The two exact BdG projectors are $(I\pm H/E)/2$ at $\pm E$, where $E=\sqrt{\xi^2+\Delta^2}$. Add a negative copy of the positive-energy projector at $-E$ and overestimate the positive line by four percent.

With Eigen enabled, fit the residues with particle-hole symmetry and unit total mass. Output columns are energy, particle and hole diagonal weights for spin up, and the anomalous up/down weight. Its sign reverses although both spectral matrices are positive semidefinite. The chosen errors push the solution against the positivity boundary at the exact projectors.
