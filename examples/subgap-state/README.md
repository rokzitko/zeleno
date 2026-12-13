# Surface spectral weight of a dimerized chain

A semi-infinite chain with alternating hoppings $t$ and $u>t$ and vanishing site energies supports a zero-energy end state when the first bond is weak. Its weight on the terminal site accounts for the deficit in the integrated local continuum. The input specifies $t,u$ and the number of intervals per band.

![The zero mode occupies alternate sites. The probability on the first site is the residue of the pole in the end-site spectrum.](../../docs/figures/subgap-state.png)

Removing the end site exposes the opposite termination. Thus the two surface functions satisfy $G_A=1/(z-t^2G_B)$ and $G_B=1/(z-u^2G_A)$. Solving the quadratic with $G_A\sim1/z$ gives the hybridization density of $\Delta=t^2G_B$:

$$
A_\Delta(E)=\frac{\sqrt{(E^2-a^2)(b^2-E^2)}}{2\pi |E|},
\qquad a=u-t<|E|<b=u+t .
$$

The hybridization density vanishes elsewhere. The same solution gives the local continuum $A_{A,c}=A_\Delta/u^2$. Both square-root factors are treated analytically and only the regular prefactor is interpolated. The residue at the solution of $E-\Delta(E)=0$ in the gap completes the local spectrum.

For comparison, the strong-bond termination has $A_{B,c}=A_\Delta/t^2$ and no discrete state. In the bulk, averaging the two branches $E_\pm(k)=\pm\sqrt{t^2+u^2+2tu\cos k}$ with equal site weights gives $|E|/[\pi\sqrt{(E^2-a^2)(b^2-E^2)}]$ on the same intervals. The bulk singularities thus become square-root onsets at the surface.

An independent derivation follows from the zero-mode wave function, whose nonzero amplitudes are proportional to $(-t/u)^j$ on alternate sites, starting at $j=0$. Normalization gives the end-site weight $1-(t/u)^2=0.75$. The columns give the energy, residue, continuum weight and total weight. With 64 intervals the interpolation error in the normalization is approximately $6\times10^{-8}$ and decreases with mesh refinement. The zero mode is a pole of the local propagator, not of its inverse.
