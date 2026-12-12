# A hard gap or a pseudogap?

A local spectrum that vanishes at the chemical potential can have either a finite excitation threshold or low-energy states arbitrarily close to zero. A threshold scan distinguishes these possibilities for an exactly known interpolant. No single nonzero cutoff suffices.

## Two bands with the same sum rules

Compile `example.cpp` or run `python example.py`. The columns are energy and two densities on $[-1,1]$, zero outside. Linear interpolation represents both functions exactly:

$$
A(E)=4\max(|E|-1/2,0),\qquad B(E)=|E|.
$$

Both have unit mass, zero first moment and half filling. Their difference changes sign at $|E|=2/3$, inside a panel. `spectral_distance` integrates the absolute difference, splitting at the crossing. It gives $2/3$, twice the mass that must be moved. Integrating the signed difference would give zero.

## Expected results

`suppression` returns the connected interval containing zero with density at most $c$. The positive edges are $1/2+c/4$ and $c$:

| $c$ | Hard left | Hard right | Soft left | Soft right |
|---:|---:|---:|---:|---:|
| 0.20 | -0.55 | 0.55 | -0.20 | 0.20 |
| 0.05 | -0.5125 | 0.5125 | -0.05 | 0.05 |
| 0 | -0.5 | 0.5 | 0 | 0 |

The hard gap extrapolates to full width one. The soft interval collapses to a point. An absent crossing on a finite mesh would indicate that the edge was not bracketed, not that it was zero.

## Propagating fluctuations in gap filling

The Python program also takes four independent bins $A+p(B-A)$ with $p=0,1/8,1/4,1/8$. The transform is linear. At $z=i/2$, direct integration of $A$ and $B$ against $0.5/(0.25+E^2)$ gives $Y_A=0.54557925$ and $Y_B=0.80471896$. Thus

$$
Y=-\mathrm{Im}\thinspace G(i/2)=Y_A+(Y_B-Y_A)/8=0.57797171,
\qquad s_Y=\frac{Y_B-Y_A}{8\sqrt6}=0.01322417.
$$

`propagate_transform` preserves the anticorrelation between center and edge weights. The mean spectrum already has no hard gap. A smooth imaginary-axis observable with a small statistical error need not identify the threshold. For measured densities repeat the scan at different broadening widths and mesh spacings.
