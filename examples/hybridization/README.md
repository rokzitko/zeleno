# Hybridization of an asymmetric dimer

Extracting a bath by subtracting an inverse propagator from a bare inverse is algebraically simple. On the imaginary axis it can require recovering a quantity of order $1/\omega$ from two numbers of order $\omega$. This two-site problem has an independent answer at every frequency.

## Two equivalent descriptions

Run `python example.py` or compile `example.cpp`. Each row is an energy and the spectral weight of that eigenstate on the first site. The resolvent is

$$
G(z)=\frac{3/4}{z+1}+\frac{1/4}{z-1}
=\frac{z-1/2}{z^2-1}.
$$

The local density of states on the first site has mean $-1/2$. The second site has energy $1/2$
and the hopping is $\sqrt{3}/2$. Eliminating the second site gives

$$
\Delta(z)=\frac{3/4}{z-1/2}.
$$

For an arbitrary normalized band with mean $m$, form $H_k=\int (E-m)^k A(E)/(z-E)\thinspace dE$. Then $\Delta=H_2-H_1^2/G$. `lattice_hybridization` evaluates this weighted combination. `hybridization` instead takes the assembled $\zeta=z+1/2$ and evaluates $\zeta-1/G$.

## Expected results

At $z=i\omega$ the scaled columns approach constants:

| $\omega$ | $\omega^2\mathrm{Re}\thinspace\Delta$ | $-\omega\mathrm{Im}\thinspace\Delta$ |
|---:|---:|---:|
| 1 | -0.3 | 0.6 |
| 10 | -0.37406484 | 0.74812968 |
| $10^{12}$ | -0.375 | 0.75 |

The final comment identifies the worst **direct** subtraction, at $10^{12}$. At that frequency the imaginary correction is about $7.5\times10^{-13}$ while the two operands are about $10^{12}$.

## Reading the tail

The last limit is the squared hopping, also the local spectral variance. The other is minus that weight times the bath energy. Exchanging the spectral weights leaves the variance fixed but changes the sign of the real tail. A vanishing direct result on this scale would indicate loss of precision, not decoupling of the second site.
