# Loss of precision in the high-frequency self-energy

For the half-filled Hubbard atom with $U=2$ and the static shift absorbed into the chemical potential, $G_0(z)=1/z$, $G(z)=z/(z^2-1)$ and $\Sigma(z)=1/z$. The input contains selected positive frequencies and the two imaginary parts; both real parts vanish by symmetry. This sparse mesh suffices for pointwise inversion but is incomplete for Fourier summation.

$$
\Sigma=G_0^{-1}-G^{-1},\qquad
\kappa=\frac{|G_0^{-1}|+|G^{-1}|}{|\Sigma|}=1+2\omega_n^2 .
$$

The columns give the frequency, the imaginary part of the self-energy, $\log_{10}\kappa$ and the signed residual $1+\omega_n\mathrm{Im}\thinspace\Sigma$. The analytic cancellation factor refers to unrounded values. The reference uses 60-digit arithmetic in mpmath to invert the stored double-precision data. At the highest frequencies almost all significant digits of $\Sigma$ may be lost even when substitution into the Dyson equation reproduces $G$ to high precision.

![Digits at risk in the difference of inverse propagators and the nonzero residuals from high-precision inversion of rounded data.](../../docs/figures/dyson-grid.png)

The diagnostic flags cancellation factors above $10^8$. At this amplification a relative input error of order $10^{-10}$ can already produce a percent error in the self-energy. A known high-frequency expansion or an independently measured estimator is preferable in this regime.
