# Completing a spectrum with inverse-square tails

An abrupt cutoff of a nonzero spectral density introduces a logarithmic singularity in the real part of the propagator. For a model with a known high-energy tail one can calculate both the cancellation of this singularity and the contribution of the omitted states to the occupation.

## Continuation of the spectral density

The two rows of `input.dat` are the endpoints of a constant band. With energies in units of the matching frequency, the full spectral density is

$$
A(E)=\begin{cases}
1/4 & |E|\le 1,\\
1/(4E^2)& |E|>1.
\end{cases}
$$

The list `[0.,0.,.25]` specifies the coefficients of $1,1/E,1/E^2$ in the density. The interior weight is $1/2$ and each exterior contributes $1/4$. The completed spectrum satisfies the normalization sum rule, but its absolute first moment diverges. A high-frequency moment expansion for a compact spectrum is therefore inapplicable.

![The inverse-square tails restore half the total spectral weight and remove the logarithmic divergence at the cutoff.](../../docs/figures/spectral-tail.png)

## Expected results

The columns give the real and imaginary parts of $z$ and of $G(z)$.
At $z=i$ the compact interval contributes $-i\pi/8$. Substitution
$u=1/E$ in the exterior integral gives $-i(1/2-\pi/8)$, so $G(i)=-i/2$.

| Argument | $\mathrm{Re}\thinspace G$ | $\mathrm{Im}\thinspace G$ |
|---|---:|---:|
| $-1+i0^+$ | -0.5 | -0.7853981634 |
| $0+i0^+$ | 0 | -0.7853981634 |
| $1+i0^+$ | 0.5 | -0.7853981634 |
| $i$ | 0 | -0.5 |

At either join the two divergent real parts cancel because the density is continuous. Only their sum exists; `exterior` is `None`. Halving the exterior coefficient would destroy this cancellation.

## Occupied weight

Evenness and $f(E)+f(-E)=1$ imply that exactly half the available spectral weight is occupied at every temperature. The comment lines at $\beta=4$ therefore give compact occupation $0.25$, completed occupation $0.5$ and completed $G(\beta^-)=-0.5$. Rescaling the compact band to unit weight would also give $n=0.5$, but it would double the density at the Fermi level.
