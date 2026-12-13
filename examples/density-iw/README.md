# Matsubara Green's function of a rectangular band

Consider a constant spectral density $1/3$ on $[-1,2]$ at inverse temperature $\beta=16$. The lowest positive fermionic frequency is $\pi/16$. The spectral integral at the complex arguments $i\omega_n$ returned by `matsubara_grid` has the analytic form

$$
G(z)=\int_{-1}^{2}\frac{dE}{3(z-E)}
=\frac{\log(z+1)-\log(z-2)}{3}.
$$

The columns are the **real** frequency $\omega_n$, the two components of $G(i\omega_n)$ and $-\omega_n\mathrm{Im}\thinspace G$. The last approaches one by normalization. The real part approaches $-M_1/\omega_n^2$ with $M_1=1/2$; dropping it would erase the band asymmetry.

![Positive fermionic frequency samples and the approach of the scaled imaginary and real parts to the zeroth and first moments.](../../docs/figures/density-iw.png)

The reference uses principal logarithms in the upper half-plane. The first column contains $\omega_n$, so its use as a real argument would yield the retarded boundary value. Evaluation at $i\omega_n$ is a direct spectral integral and requires no analytic continuation of numerical data.
