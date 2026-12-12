# Hybridization of two orbitals

Use the ordered basis $(0,1)$, energies $(-0.3,0.3)$ and hopping $V_{01}=0.4i$, $V_{10}=-0.4i$. With $z=\omega+0.06i$, build the diagonal bare propagator and solve $G=(G_0^{-1}-V)^{-1}$. Eigen is needed in both interfaces.

$$
A(\omega)=\frac{G^\dagger-G}{2\pi i}.
$$

Columns: frequency, the two diagonal densities and the imaginary part of the off-diagonal density. The levels repel to $\pm\sqrt{0.3^2+0.4^2}=\pm0.5$. The lower line has weight 0.8 on orbital zero, the upper line 0.2. The reference diagonalizes the Hamiltonian and sums the broadened eigenprojectors.

![Orbital densities and the signed coherence](../../docs/figures/matrix-orbitals.png)

The coherence changes sign between the two lines; positivity concerns the eigenvalues of the full density. Elementwise imaginary parts would lose its phase. Reverse the sign of the hopping: the coherence reverses but both diagonal curves stay fixed.
