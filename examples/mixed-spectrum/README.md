# A continuum and two bound states

An impurity coupled to a band of finite width can have bound states outside the band. A table of the band alone then appears to violate the fermionic sum rule. How much spectral weight is missing, and how much of it is occupied?

## Separate a density from a mass

Run `python example.py` in this directory or compile `example.cpp`. Energies are relative to the chemical potential and the result is for one spin. `input.dat` gives energy and the **regular density per unit energy**. Linear interpolation through the three points is exact for this model:

$$
A_c(E)=\frac14\max(1-|E|/2,0),\qquad
G(z)=\int_{-2}^2\frac{A_c(E)}{z-E}\thinspace dE
     +\frac{0.2}{z+3}+\frac{0.3}{z-3}.
$$

Each pole argument is an energy and a dimensionless **integrated weight**. Multiplying its weight by a mesh spacing would make the answer depend on the resolution of an unrelated table.

## Expected results

For $M_k=\int E^k A(E)\thinspace dE$ and $n=\int f(E)A(E)\thinspace dE$, the three printed columns can be checked term by term:

| Contribution | $M_0$ | $M_1$ | $n$ at $T=0$ |
|---|---:|---:|---:|
| Triangle | 0.50 | 0 | 0.25 |
| Lower line | 0.20 | -0.60 | 0.20 |
| Upper line | 0.30 | 0.90 | 0 |
| Total | 1 | 0.30 | 0.45 |

The Python program also prints the diagnostic statuses and `continuum(-3)`. The latter is zero even though a particle can be removed at energy $-3$. The discrete contribution is in `poles`, not in the regular density.

## What the asymmetry measures

The continuum is even, so its first moment vanishes and half of it is filled. The imbalance of the two bound states shifts the spectral mean upwards and reduces the occupation below one half. Interchanging the two pole weights reverses $M_1$ and gives $n=0.55$ without changing the table. Renormalizing the triangle alone would erase both effects.
