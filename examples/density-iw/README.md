# A density on the fermionic Matsubara mesh

Take a flat density $1/3$ between $-1$ and $2$. At inverse temperature $\beta=16$ the first fermion frequency is $\pi/16$, not zero. Evaluate the spectral integral at the complex arguments returned by `matsubara_grid`. Integrating the flat band analytically gives

$$
G(z)=\int_{-1}^{2}\frac{dE}{3(z-E)}
=\frac{\log(z+1)-\log(z-2)}{3}.
$$

The columns are the **real** frequency $\omega_n$, the two components of $G(i\omega_n)$ and $-\omega_n\mathrm{Im}\thinspace G$. The last approaches one by normalization. The real part approaches $-M_1/\omega_n^2$ with $M_1=1/2$; dropping it would erase the band asymmetry.

![Positive fermionic frequency samples](../../docs/figures/density-iw.png)

The reference uses principal logarithms in the upper half-plane. Passing the first column directly to the spectrum would instead evaluate a retarded curve. This is a forward integral, so no analytic continuation is involved.
