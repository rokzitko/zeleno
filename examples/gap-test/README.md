# Distinction between a hard gap and a linear pseudogap

A vanishing density at the chemical potential is consistent with both a finite excitation gap and a pseudogap. The distinction is apparent in the width of the interval on which the density is below a threshold $c$, extrapolated to $c=0$.

![The shaded strip denotes densities below 0.2. Only the hard gap retains a nonzero width as the threshold tends to zero.](../../docs/figures/gap-test.png)

## Two bands with the same sum rules

The columns specify the energy and two spectral densities supported on $[-1,1]$. Linear interpolation represents both functions exactly:

$$
A(E)=4\max(|E|-1/2,0),\qquad B(E)=|E|.
$$

Both densities have unit weight, vanishing first moment and half filling. Their difference changes sign at $|E|=2/3$, between mesh points. `spectral_distance` integrates the absolute difference by splitting the intervals at the crossings. The result is $2/3$, twice the spectral weight redistributed between the center and the edges. The signed difference integrates to zero.

`negative_weight` applied to $A-B$ measures the loss near zero when the hard gap opens. The two sides give $2\int_0^{2/3}(B-A)\thinspace dE=1/3$. Either spectrum alone has zero negative weight.

## Expected results

`suppression` returns the connected interval containing zero with density at most $c$. The positive edges are $1/2+c/4$ and $c$:

| $c$ | Hard left | Hard right | Soft left | Soft right |
|---:|---:|---:|---:|---:|
| 0.20 | -0.55 | 0.55 | -0.20 | 0.20 |
| 0.05 | -0.5125 | 0.5125 | -0.05 | 0.05 |
| 0 | -0.5 | 0.5 | 0 | 0 |

The width tends to unity for the hard gap and to zero for the pseudogap. If the mesh does not bracket a crossing, the corresponding edge is undetermined.

## Propagating fluctuations in gap filling

The Python program also takes four independent bins $A+p(B-A)$ with $p=0,1/8,1/4,1/8$. The transform is linear. At $z=i/2$, direct integration of $A$ and $B$ against $0.5/(0.25+E^2)$ gives $Y_A=0.54557925$ and $Y_B=0.80471896$. Thus

$$
Y=-\mathrm{Im}\thinspace G(i/2)=Y_A+(Y_B-Y_A)/8=0.57797171,
\qquad s_Y=\frac{Y_B-Y_A}{8\sqrt6}=0.01322417.
$$

`propagate_transform` retains the anticorrelation between spectral weights near the center and the band edges. The mean spectrum has no hard gap. A small statistical error in an imaginary-axis observable therefore need not imply a well-determined excitation threshold. For measured densities the threshold extrapolation also depends on the broadening and mesh spacing.
