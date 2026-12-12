# Completing a spectrum with inverse-square tails

Numerical data stop at a finite frequency. If the last sample is nonzero, setting the spectrum abruptly to zero creates a logarithmic edge in the dispersive part. Here the missing spectrum is specified exactly, so we can also calculate the error in an occupation inferred from the truncated data.

## Extend the density, not the propagator

Compile `example.cpp` or run `python example.py`. The two rows of `input.dat` are the endpoints of a constant band. With energies in units of the matching frequency, assume

$$
A(E)=\begin{cases}
1/4 & |E|\le 1,\\
1/(4E^2)& |E|>1.
\end{cases}
$$

The list `[0.,0.,.25]` gives coefficients of $1,1/E,1/E^2$ in **the density**. The interior mass is $1/2$ and each exterior contributes $1/4$. The resulting $G$ is normalized even though the absolute first moment diverges. Do not apply a compact high-frequency moment expansion to the completed measure.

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

Evenness and $f(E)+f(-E)=1$ imply that exactly half the available mass is occupied at every temperature. The comment lines at $\beta=4$ therefore give compact occupation $0.25$, completed occupation $0.5$ and completed $G(\beta^-)=-0.5$. Rescaling the compact band to unit weight would also give $n=0.5$, but it would double the density at the Fermi level.
