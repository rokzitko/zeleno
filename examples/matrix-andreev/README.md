# Andreev bound states of a superconducting resonant level

Couple a noninteracting dot to a half-filled tight-binding BCS chain. The input gives gap $\Delta$, outer quasiparticle edge $B$, level $\epsilon_d$, hopping squared $v^2$ and panel count. Use the reduced spinor $(d_\uparrow,d_\downarrow^\dagger)^T$ with Pauli matrices $\tau_i$. The dot Hamiltonian is $\epsilon_d\tau_z$ and the real tunneling matrix is $v\tau_z$.

The two tunneling factors reverse the sign of the anomalous component. Inside the gap the exact hybridization is

$$
\Delta_d(E)=-c(E)(EI-\Delta\tau_x),\qquad
c(E)=\frac{v^2}{\sqrt{(\Delta^2-E^2)(B^2-E^2)}} .
$$

The program supplies the continuous spectral measure of this function, factoring out both inverse square roots. The negative band has the opposite anomalous sign. No pairing is put on the dot by hand.

Check the energies against $E^2(1+c)^2=\epsilon_d^2+c^2\Delta^2$. The positive root is about 0.24938. The table gives energy, electron residue and anomalous residue. The two electron weights add to about 0.892; the rest of the weight lies outside the search interval. The anomalous residues have opposite signs. The table uses 64 linear panels per band, so the exact dispersion equation holds up to interpolation error. Refine the mesh before interpreting a small shift of the root.

The reduced spinor here does not implement the full redundant particle-hole exchange. Use `reflected()` on a band with the correct coherence factors rather than imposing the full-spinor constraint on this block.
