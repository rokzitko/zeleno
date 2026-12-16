# A level coupled to a wide band

A noninteracting impurity level at $\epsilon=0.25$ is coupled to a reservoir of constant DOS in the wide-band limit. The real shift is included in $\epsilon$ and the retarded hybridization function is $-i\Gamma$, with $\Gamma=0.125$. The impurity Green's function is thus the resolvent of an isolated level of unit weight evaluated at $\omega+i\Gamma$:

$$
G^R=\frac{1}{\omega-\epsilon+i\Gamma},\qquad
A=\frac{\Gamma/\pi}{(\omega-\epsilon)^2+\Gamma^2}.
$$

The columns give the frequency, density and the real and imaginary parts of the propagator. At resonance the real part crosses zero, the imaginary part is $-8$ and the density reaches $8/\pi$. The full width at half maximum is $2\Gamma$. The reference uses real arithmetic after rationalizing the denominator.

![Lorentzian resonance and its retarded propagator. The bar marks the full width at half maximum and the darker area the occupied part in the displayed interval at zero temperature.](../../docs/figures/resonant-level.png)

Translate the mesh by $-\epsilon$ before calling `central_peak`. The two half-height crossings lie on mesh points at $-0.125$ and $0.125$ in the shifted coordinates, giving a width of $0.25$. For a resonance between knots, refine the grid to check the linear interpolation error.

Integration over the entire occupied half-axis gives the zero-temperature occupation per spin, $1/2-\arctan(\epsilon/\Gamma)/\pi=0.14758$. The integral reported for $[-2,0]$ omits the lower Lorentzian tail. Doubling the integration range at fixed mesh spacing isolates this cutoff error. A further imaginary offset in the frequency would add to the physical half-width $\Gamma$.

`check_friedel` uses the full occupation. The phase shift gives $\sin^2(\pi n)=\Gamma^2/(\epsilon^2+\Gamma^2)=0.2$, equal to $\pi\Gamma A(0)$. Here $\Gamma$ is the physical hybridization, not an additional resolution parameter.
