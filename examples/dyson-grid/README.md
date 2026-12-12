# Does a successful Dyson round trip imply an accurate self-energy?

For the half-filled Hubbard atom with the static shift absorbed, $U=2$, $G_0(z)=1/z$ and $G(z)=z/(z^2-1)$. The self-energy is $1/z$. The file contains selected positive frequencies and the two imaginary parts; symmetry makes both real parts zero. The sparse grid is suitable for pointwise inversion, **not** a Fourier sum.

$$
\Sigma=G_0^{-1}-G^{-1},\qquad
\kappa=\frac{|G_0^{-1}|+|G^{-1}|}{|\Sigma|}=1+2\omega_n^2 .
$$

Read frequency, imaginary self-energy, $\log_{10}\kappa$ and the signed residual $1+\omega_n\mathrm{Im}\thinspace\Sigma$. The analytic factor applies before rounding. The reference uses mpmath with 60 digits to invert the **stored doubles**. At the top of the mesh almost all available precision can be lost, even though reconstructing $G$ passes to high precision.

![Digits at risk in the difference of inverse propagators](../../docs/figures/dyson-grid.png)

The diagnostic flags factors above $10^8$. For relative errors around $10^{-10}$ in the input, a factor this large can already make percent accuracy questionable. Use a known high-frequency expansion or an independently measured estimator where the difference is unresolved.
