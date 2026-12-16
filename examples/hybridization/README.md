# Hybridization of an asymmetric dimer

At large imaginary frequency, direct extraction of the hybridization function from the Dyson equation involves a difference of two terms of order $\omega$ whose result is of order $1/\omega$. The asymmetric dimer permits a comparison with an exact expression over the entire frequency range.

## Two equivalent descriptions

Each row specifies an eigenenergy and the spectral weight of that eigenstate on the first site. The corresponding diagonal resolvent is

$$
G(z)=\frac{3/4}{z+1}+\frac{1/4}{z-1}
=\frac{z-1/2}{z^2-1}.
$$

The local density of states on the first site has mean $-1/2$. The second site has energy $1/2$
and the hopping is $\sqrt{3}/2$. Eliminating the second site gives

$$
\Delta(z)=\frac{3/4}{z-1/2}.
$$

For an arbitrary normalized band with mean $m$, form $H_k=\int (E-m)^k A(E)/(z-E)\thinspace dE$. Then $\Delta=H_2-H_1^2/G=H_1/G$. `lattice_hybridization` uses the weighted integrals. `hybridization` instead takes $\zeta=z+1/2$ and a single sample of $G$. It forms the compensated residual $\zeta G-1$ before division by $G$.

![Site energies and hopping of the dimer. The weighted integral retains the squared hopping while the sampled estimate can even change sign. The vertical scale is logarithmic outside the interval from minus one to one.](../../docs/figures/hybridization.png)

## Expected results

At $z=i\omega$ the scaled columns from `lattice_hybridization` approach constants:

| $\omega$ | $\omega^2\mathrm{Re}\thinspace\Delta$ | $-\omega\mathrm{Im}\thinspace\Delta$ |
|---:|---:|---:|
| 1 | -0.3 | 0.6 |
| 10 | -0.37406484 | 0.74812968 |
| $10^{12}$ | -0.375 | 0.75 |

The final comment reports zero attainable digits for the sampled bath at $\omega=10^{12}$. The imaginary correction is about $7.5\times10^{-13}$ while the two operands are about $10^{12}$. A relative error of order $10^{-16}$ in $G$ can shift the inferred bath by order $10^{-4}$. Even a highly accurate evaluation of the residual for that sample cannot resolve the physical tail.

## High-frequency coefficients

The limit of $-\omega\mathrm{Im}\thinspace\Delta$ is the squared hopping, equal to the local spectral variance. The limit of $\omega^2\mathrm{Re}\thinspace\Delta$ is minus the product of this variance and the bath energy. Exchanging the spectral weights leaves the variance invariant and reverses the sign of the real tail.
