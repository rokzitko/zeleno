# Loss of precision in the high-frequency self-energy

For the half-filled Hubbard atom with $U=2$ and the static shift absorbed into the chemical potential, $G_0(z)=1/z$, $G(z)=z/(z^2-1)$ and $\Sigma(z)=1/z$. The input contains selected positive frequencies and the two imaginary parts; both real parts vanish by symmetry. This sparse mesh suffices for pointwise inversion but is incomplete for Fourier summation.

$$
\Sigma=G_0^{-1}-G^{-1},\qquad
\kappa=\frac{|G_0^{-1}|+|G^{-1}|}{|\Sigma|}=1+2\omega_n^2 .
$$

The output columns give the frequency, the imaginary part of the self-energy, $\log_{10}\kappa$, the signed residual $1+\omega_n\mathrm{Im}\thinspace\Sigma$ and the estimate `attainable_digits` for binary64 inputs. The analytic cancellation factor above refers to unrounded values. The reference uses 60-digit arithmetic in mpmath to invert the stored samples and computes the last column as $\max(0,52\log_{10}2-\log_{10}\kappa)$.

![Digits at risk and estimated digits remaining in the self-energy, compared with nonzero residuals from high-precision inversion of the rounded samples.](../../docs/figures/dyson-grid.png)

At $\omega_n=1$ the estimate is 15.18 digits. At the last point, $\omega_n=67108863$, it is zero, although the actual relative error is only $4.47\times10^{-8}$. The estimate measures sensitivity to possible perturbations, not the particular rounding error in the file. Reconstructing $G$ from the extracted $\Sigma$ succeeds in both cases.

The diagnostic flags cancellation factors above $10^8$. At this amplification a relative input error of $10^{-10}$ can already produce a percent error in the self-energy: `attainable_digits(1e8, 1e-10)` gives two. A known high-frequency expansion or an independently measured estimator is preferable in this regime.
