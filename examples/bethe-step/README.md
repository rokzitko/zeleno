# One Bethe-lattice DMFT update

Use the semicircular density with half-bandwidth $D=1$, hopping scale $t=D/2$, and a trial local self-energy $\Sigma(z)=0.16/z$. The Hartree shift cancels the chemical potential at particle-hole symmetry. At $\beta=32$, set $q=i\omega_n-\Sigma(i\omega_n)$ and compute

$$
G=\int\frac{\rho(E)}{q-E}\thinspace dE,\qquad
\Delta=q-G^{-1}=t^2G,\qquad
\mathcal G_0=(i\omega_n-\Delta)^{-1}.
$$

Read frequency and imaginary parts of the local propagator, bath, Weiss field and sampled-minus-analytic bath. The real parts vanish by symmetry. The analytic transform must satisfy the Bethe identity; applying Dyson to the updated Weiss field must recover $G$. This checks one update, not convergence of an impurity solver.

![Local propagator, hybridization and new Weiss field in bandwidth units](../../docs/figures/bethe-step.png)

`generate.py` samples 257 equally spaced points. Linear interpolation near the square-root edges leaves mass 0.99974158. The default normalization check rejects it. For this known discretization we explicitly allow $3\times10^{-4}$; the centered bath calculation uses the represented mass $M_0$ in $q-M_0/G_{\rm tab}$. The reference integrates the linear table panel by panel. Refine the grid to test the discrepancy. Do not silently normalize an unknown solver spectrum or subtract the static shift twice.
