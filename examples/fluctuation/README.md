# Fluctuation–dissipation relation and the choice of chemical potential

A given retarded Green's function is compatible with different distributions of occupied and unoccupied states. The fluctuation–dissipation relation tests the consistency of the distribution with a specified temperature and chemical potential. The input frequencies lie on both sides of zero.

## Distribution at fixed retarded propagator

For a level at zero energy the half-width is the sum of two wide-band contributions. The first is included in the bare propagator and the second in the retarded self-energy:

$$
G_0^R=\frac{1}{\omega+0.5i},\qquad
\Sigma^R=-0.5i,\qquad
G^R=[(G_0^R)^{-1}-\Sigma^R]^{-1}=\frac1{\omega+i}.
$$

`dyson` calculates the resonance and `self_energy` recovers the second contribution. The constant widths correspond to the wide-band limit. With $D=2i\thinspace\mathrm{Im}\thinspace G^R=-2i/(1+\omega^2)$ and $f_\delta=f(\omega-\delta,T)$ at $T=0.25$, the other components are

$$
G^<=-f_\delta D,\qquad G^>=(1-f_\delta)D,\qquad
G^K=G^>+G^<=\tanh[(\omega-\delta)/(2T)]D .
$$

![A chemical-potential shift displaces the zero of the Keldysh component. The dots mark the five frequencies used to test the thermal relation.](../../docs/figures/fluctuation.png)

## Expected maximum absolute residuals

At the original frequencies `diagnose_fdt` tests the unshifted equilibrium relation $G^K=\tanh[\omega/(2T)]D$.

| Shift | $G^>-G^<-D$ | Real part of $G^K$ | Thermal relation |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 0.25 | 0 | 0 | 0.92423431 |
| 0.50 | 0 | 0 | 1.52318831 |

Zeros are up to rounding. On this grid the largest thermal mismatch occurs at $\omega=0$, with magnitude $2\tanh(\delta/2T)$. The other two identities hold for **any real** $f_\delta$.

## Interpretation of a finite residual

The shifted distributions are thermal with respect to a different chemical potential. Replacing `w` by `w-bias` in the diagnostic restores agreement. A violation of the relation at the nominal chemical potential is therefore insufficient evidence for a driven state or noncausal damping. Its interpretation requires consistent energy origins and normalizations of all three components.
