# Resolution of the Fermi-liquid scattering rate

A stable estimate of the quasiparticle residue need not imply a resolved scattering rate. The input specifies the frequency relative to the chemical potential and the real and imaginary parts of a retarded self-energy, all in the same energy unit.

## Linearizing the inverse propagator

The table represents a local expansion, valid only near zero:

$$
\Sigma^R=0.3-3\omega-i(10^{-6}+\omega^2),\qquad
Z=\frac{1}{1-\partial_\omega\mathrm{Re}\thinspace\Sigma^R(0)},\quad
c=-\mathrm{Im}\thinspace\Sigma^R(0).
$$

At a momentum where the static shift cancels the bare inverse at zero, $G^R\simeq Z/(\omega+iZc)$ to linear order in frequency. The width of this peak is set by $Zc$, whereas the fit reports $c$. The damping fit includes the quadratic term; fitting a constant to the whole window would substantially overestimate the intercept.

![The slope fixes the residue. The scattering rate at zero lies below the numerical resolution and far below the secant through the neighboring points.](../../docs/figures/low-energy.png)

## Expected results

| Quantity | Inner, $h=0.1$ | Outer, $h=0.2$ | Diagnostic |
|---|---:|---:|---|
| $Z$ | 0.25 | 0.25 | passed |
| $c$ | 0.000001 | 0.000001 | inconclusive |

The numerical row gives the fit over the inner interval; the reference column of the diagnostic report gives the outer fit. A third fit uses $h=0.05$. The three intervals contain 3, 5 and 7 points and yield values of $Z$ agreeing within $0.01$, so the widest interval is selected (`selected.half_width` is $0.2$).

## Sensitivity to the zero-frequency sample

If the sample at zero is omitted, the secant through the nearest frequencies still gives $Z=0.25$, whereas linear interpolation of the damping from $\pm0.05$ gives $0.002501$. The excess is exactly $0.05^2$. Even the correct quadratic intercept lies a factor of 100 below the specified resolution $10^{-4}$. Agreement between the fits thus establishes neither a finite scattering rate at this scale nor its temperature dependence.
