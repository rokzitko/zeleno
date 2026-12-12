# Thermal smoothing on a coarse grid

In linear response the negative Fermi derivative averages a spectrum over a thermal energy range. If the measured density is smooth on that scale, is a coarse sampling of the kernel itself harmless? A piecewise-linear spectrum with an exact answer distinguishes two discretization errors.

## One spectrum, two integrations

Compile `example.cpp` or run `python example.py`. The input is the normalized triangular density
$A(E)=\max(1-|E|,0)$. The grid spacing is $2.5$ times the width $\sigma=0.2$.
Compare the discrete cell sum with the integral of the linear interpolant.
In particular, the latter gives nonzero values at the original endpoints.

`nrg_convolve` samples the kernel at interior grid points with cell widths $0.5$ and retains the original endpoints. `thermal_convolve` integrates the straight segments and continues the endpoint values, here both zero. Its target is

$$
\bar A(x)=\int\frac{A(E)}{4\sigma\cosh^2[(x-E)/(2\sigma)]}\thinspace dE
=A(x)+L(x+1)-2L(x)+L(x-1),
$$

where $L(x)=\sigma\log(1+\exp(-|x|/\sigma))$. Define the ramp $r(u)=\max(u,0)$. The triangle is a sum of three ramps $r(E-a)$ starting at $a=-1,0,1$ with coefficients $1,-2,1$. Integrating each ramp against the thermal kernel gives $r(x-a)+L(x-a)$.

## Expected results

The mesh diagnostic gives $0.5/0.2=2.5$, above the default limit one. Both results are even:

| Frequency magnitude | Cell sum | Integrated interpolant |
|---:|---:|---:|
| 0 | 0.80025929 | 0.72542727 |
| 0.5 | 0.49606936 | 0.48433264 |
| 1 | 0 | 0.13595238 |

## The edge is not a boundary condition

At an edge the thermal kernel still samples nonzero density on the inner side of the band. The nonzero endpoint is therefore expected. Here adding more knots on the same straight lines improves the interior cell sum without changing the exact interpolant. The cell prescription will still copy the endpoints; extend the grid with explicit zeros to test convergence at the old edges.
