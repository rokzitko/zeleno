# Is the scattering rate resolved?

A Fermi-liquid fit can yield a reproducible quasiparticle residue while the scattering rate remains unknown. How can one tell which part of the fit to trust? Compile `example.cpp` or run `python example.py`. The columns are real frequency relative to the chemical potential and the real and imaginary parts of a retarded self-energy, all in the same energy unit.

## Linearizing the inverse propagator

The table represents a local expansion, valid only near zero:

$$
\Sigma^R=0.3-3\omega-i(10^{-6}+\omega^2),\qquad
Z=\frac{1}{1-\partial_\omega\mathrm{Re}\thinspace\Sigma^R(0)},\quad
c=-\mathrm{Im}\thinspace\Sigma^R(0).
$$

At a momentum where the static shift cancels the bare inverse at zero, $G^R\simeq Z/(\omega+iZc)$ to linear order in frequency. The width of this peak is set by $Zc$, whereas the fit reports $c$. The damping fit includes the quadratic term; fitting a constant to the whole window would substantially overestimate the intercept.

## Expected results

| Quantity | Inner, $h=0.1$ | Outer, $h=0.2$ | Diagnostic |
|---|---:|---:|---|
| $Z$ | 0.25 | 0.25 | passed |
| $c$ | 0.000001 | 0.000001 | inconclusive |

The numerical row is the **inner** fit. The report's reference column is the outer fit. The scan adds $h=0.05$; the three windows contain 3, 5 and 7 points and agree within $0.01$ in $Z$, so `selected.half_width` is $0.2$.

## Remove the sample at zero

The nearest-point secant still gives $Z=0.25$, but linear interpolation of the damping from $\pm0.05$ gives $0.002501$. The excess is exactly $0.05^2$. Conversely, even the correct quadratic intercept is a factor 100 below the declared resolution $10^{-4}$. The agreement of fit windows cannot establish a finite lifetime at that scale, or its temperature dependence.
