# Discretization error in thermal convolution

In linear response the negative Fermi derivative averages the spectral density over an energy interval of order $T$. Even when the spectral density is represented exactly on a coarse mesh, the thermal kernel may be poorly resolved. A piecewise linear spectrum permits an analytic estimate of this error.

## One spectrum, two integrations

The normalized triangular density $A(E)=\max(1-|E|,0)$ is tabulated at intervals of $0.5$, i.e., $2.5$ times the thermal width $\sigma=0.2$. We compare a discrete sum over mesh cells with the integral of the linear interpolant.

`nrg_convolve` samples the kernel at interior grid points with cell widths $0.5$ and retains the original endpoints. `thermal_convolve` integrates the straight segments and continues the endpoint values, here both zero. Its target is

$$
\bar A(x)=\int\frac{A(E)}{4\sigma\cosh^2[(x-E)/(2\sigma)]}\thinspace dE
=A(x)+L(x+1)-2L(x)+L(x-1),
$$

where $L(x)=\sigma\log(1+\exp(-|x|/\sigma))$. Define the ramp $r(u)=\max(u,0)$. The triangle is a sum of three ramps $r(E-a)$ starting at $a=-1,0,1$ with coefficients $1,-2,1$. Integrating each ramp against the thermal kernel gives $r(x-a)+L(x-a)$.

![Sampling the Fermi derivative on the five energy knots. The cell sum overestimates the central value and misses both edge contributions.](../../docs/figures/thermal-mesh.png)

## Expected results

The mesh diagnostic gives $0.5/0.2=2.5$, above the default limit one. Both results are even:

| Frequency magnitude | Cell sum | Integrated interpolant |
|---:|---:|---:|
| 0 | 0.80025929 | 0.72542727 |
| 0.5 | 0.49606936 | 0.48433264 |
| 1 | 0 | 0.13595238 |

## Thermal weight at the band edges

At a band edge the thermal kernel samples states inside the band, giving a nonzero convolution even where the original DOS vanishes. Adding knots on the same straight segments improves the interior cell sum without changing the interpolant. Since the cell prescription copies the endpoints, a convergence test at the original edges requires extending the mesh with explicit zeros.
