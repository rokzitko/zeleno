# One Bethe-lattice DMFT update

For a semicircular DOS of half-bandwidth $D=1$ the hopping scale is $t=D/2$. We consider a trial local self-energy $\Sigma(z)=0.16/z$ at particle-hole symmetry, where the Hartree shift cancels the chemical potential. At $\beta=32$, with $q=i\omega_n-\Sigma(i\omega_n)$, the DMFT self-consistency equations give

$$
G=\int\frac{\rho(E)}{q-E}\thinspace dE,\qquad
\Delta=q-G^{-1}=t^2G,\qquad
\mathcal G_0=(i\omega_n-\Delta)^{-1}.
$$

Define `H` from the exact density $2\sqrt{1-E^2}/\pi$ using a `Band` with two square-root edges. `G = H(z-Sigma)` composes the functions before any Matsubara grid is chosen. Form `Delta = 0.25*G` and `G0 = (G.inverse()+Sigma).inverse()` once. In particular, the latter expression uses the full trial self-energy in the chosen convention.

The output gives the frequency and the imaginary parts of the local propagator, hybridization function, Weiss field and difference between the tabulated and analytic hybridizations. The real parts vanish by symmetry. At the first frequency, $\omega_0=\pi/32$, the values are $-0.537007$, $-0.134252$ and $-4.302435$. The Bethe identity and the recovery of $G$ from the updated Weiss field by the Dyson equation test the consistency of a single update. Convergence of the DMFT iteration would additionally require a self-consistent impurity solution.

![Local propagator, hybridization and new Weiss field in bandwidth units](../../docs/figures/bethe-step.png)

Linear interpolation of the 257 equidistant samples produced by `generate.py` underestimates the square-root edges, giving $M_0=0.99974158$. The default normalization test detects the deficit. For this known discretization the tolerance is set explicitly to $3\times10^{-4}$ and the centered expression for the hybridization is $q-M_0/G_{\rm tab}$. The reference integrates the linear interpolant interval by interval. Mesh refinement tests the quadrature input independently of the static shift, which has already been included in $q$. For solver data, renormalization could obscure a genuine loss of spectral weight.
