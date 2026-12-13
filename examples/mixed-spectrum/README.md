# A continuum and two bound states

For an impurity coupled to a band of finite width, part of the local spectral weight may reside in bound states outside the band. The continuum alone then exhausts only a fraction of the fermionic sum rule. The correction to the occupation depends on the distribution of the discrete weight about the chemical potential.

## Continuous and discrete spectral weights

The two columns of `input.dat` give the energy relative to the chemical potential and the regular spectral density per spin per unit energy. Linear interpolation through the three points is exact for this model:

$$
A_c(E)=\frac14\max(1-|E|/2,0),\qquad
G(z)=\int_{-2}^2\frac{A_c(E)}{z-E}\thinspace dE
     +\frac{0.2}{z+3}+\frac{0.3}{z-3}.
$$

Each pole is specified by its energy and dimensionless residue. The residue is an integrated weight; multiplication by an energy spacing would introduce a spurious mesh dependence.

![The residues give the jumps of the cumulative weight. The value at the chemical potential is the zero-temperature occupation.](../../docs/figures/mixed-spectrum.png)

## Expected results

The three output columns are the moments $M_k=\int E^k A(E)\thinspace dE$ for $k=0,1$ and the occupation $n=\int f(E)A(E)\thinspace dE$. Their separate contributions are

| Contribution | $M_0$ | $M_1$ | $n$ at $T=0$ |
|---|---:|---:|---:|
| Triangle | 0.50 | 0 | 0.25 |
| Lower line | 0.20 | -0.60 | 0.20 |
| Upper line | 0.30 | 0.90 | 0 |
| Total | 1 | 0.30 | 0.45 |

The Python program also reports the diagnostic results and `continuum(-3)`. The latter vanishes although the removal spectrum has a pole at $-3$. Its residue is given in `poles`.

## Particle-hole asymmetry

The continuum is even, so its first moment vanishes and half of it is filled. The imbalance of the two bound states shifts the spectral mean upwards and reduces the occupation below one half. Interchanging the two pole weights reverses $M_1$ and gives $n=0.55$ without changing the table. Renormalizing the triangle alone would erase both effects.
