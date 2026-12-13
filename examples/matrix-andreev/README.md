# Andreev bound states of a superconducting resonant level

A noninteracting quantum dot is coupled to a half-filled tight-binding BCS chain. The input specifies the gap $\Delta$, outer quasiparticle edge $B$, dot level $\epsilon_d$, squared hopping $v^2$ and number of intervals. In the reduced Nambu basis $(d_\uparrow,d_\downarrow^\dagger)^T$ the dot Hamiltonian is $\epsilon_d\tau_z$ and the real tunneling matrix is $v\tau_z$, where $\tau_i$ are Pauli matrices.

The two tunneling factors reverse the sign of the anomalous component. Inside the gap the exact hybridization is

$$
\Delta_d(E)=-c(E)(EI-\Delta\tau_x),\qquad
c(E)=\frac{v^2}{\sqrt{(\Delta^2-E^2)(B^2-E^2)}} .
$$

The continuous spectral density of the hybridization is specified with both inverse-square-root factors treated analytically. The anomalous component has opposite signs in the two bands. Pairing on the dot is induced entirely by tunneling.

![Avoided crossing of the Andreev levels. The electron spectral weight passes from the lower to the upper branch as the dot level increases.](../../docs/figures/matrix-andreev.png)

The map shows the electron component of the analytic dot resolvent at $\eta=0.01\Delta$. The curves on the right give the unbroadened electron residues of both poles and the anomalous residue of the upper pole. The markers correspond to $\epsilon_d=0.25$.

The bound-state energies satisfy $E^2(1+c)^2=\epsilon_d^2+c^2\Delta^2$, with a positive root near $0.24938$. The table gives the energy, electron residue and anomalous residue. The electron residues sum to approximately $0.892$; the remainder of the spectral weight lies outside the search interval. The anomalous residues have opposite signs. The numerical result uses 64 linear intervals per band. Its deviation from the analytic root can be assessed by mesh refinement.

In this reduced spinor the particle-hole transformation differs from that in the full redundant basis. The negative-energy band is obtained with `reflected()` and the appropriate coherence factors. The full-spinor constraint does not apply to this block.
