# Hybridization of two orbitals

In the ordered basis $(0,1)$ the orbital energies are $(-0.3,0.3)$ and the hopping matrix elements are $V_{01}=0.4i$, $V_{10}=-0.4i$. The diagonal bare propagator determines $G=(G_0^{-1}-V)^{-1}$ at $z=\omega+0.06i$. Both implementations require Eigen.

$$
A(\omega)=\frac{G^\dagger-G}{2\pi i}.
$$

Columns: frequency, the two diagonal densities and the imaginary part of the off-diagonal density. The levels repel to $\pm\sqrt{0.3^2+0.4^2}=\pm0.5$. The lower line has weight 0.8 on orbital zero, the upper line 0.2. The reference diagonalizes the Hamiltonian and sums the broadened eigenprojectors.

![Level repulsion as the hopping increases. The dots mark the two energies used to calculate the orbital densities and signed coherence.](../../docs/figures/matrix-orbitals.png)

The off-diagonal coherence changes sign between the two resonances. Positivity is a condition on the eigenvalues of the spectral matrix. Taking the imaginary part of each matrix element separately would discard the phase of the coherence. Reversing the sign of the hopping reverses the coherence and leaves the diagonal spectra invariant.
