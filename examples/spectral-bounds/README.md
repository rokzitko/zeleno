# What can imaginary frequencies tell us without continuation?

The two columns of the input specify **different** experiments: a single probe at $i\eta$ and a set of $N$ positive fermionic frequencies at $\beta=8$. Energies are in eV.

## A line between two bands

For the impurity in the two-band semiconductor the host density is $1/2$ on $1<|E|<2$. The level is at zero and the coupling is one. Apart from a possible pole at zero there is no impurity weight within radius one. The total weight is unity. The exact residue $2/3$ follows from the slope of the inverse propagator; it is not supplied to the bound calculation.

The probe measures $P=-\eta\thinspace\mathrm{Im}\thinspace G(i\eta)$. Its kernel $\eta^2/(\eta^2+E^2)$ equals one on the line and is at most $\eta^2/(\eta^2+1)$ elsewhere. Thus $P-(1-P)\eta^2\le Z\le P$. At $\eta=0.1$ the allowed interval is $[0.664636,0.667957]$ to six decimals. Without the independently known exclusion region, even a continuous narrow peak could give the same probe value.

## Occupation of an asymmetric pair of lines

Use weights $0.4,0.6$ at $-0.5,1$. This gives $M_1=0.4$ and $M_2=0.7$. The exact occupation is $0.4/(1+e^{-4})+0.6/(1+e^8)$. After including the leading real tail $-M_1/\omega_n^2$, positivity bounds the absolute contribution of the remaining pairs by $M_2\beta^2/(16\pi^3N^2)$. The reference computes the leading tail using the trigamma function.

![Bounds on a pole weight and an occupation. Solid lines give the exact observables and the shaded intervals use only the stated constraints.](../../docs/figures/spectral-bounds.png)

The columns give $\eta$, the two bounds on $Z$, $N$ and the two bounds on the per-spin occupation. Both intervals use exact input data; no statistical uncertainty is assumed.
