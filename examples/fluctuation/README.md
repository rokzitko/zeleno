# Is the distribution thermal in the chosen energy frame?

The same retarded resonance can be populated in different ways. Which consistency check detects a shift of the distribution relative to the stated chemical potential? Compile `example.cpp` or run `python example.py`. The input lists real frequencies on both sides of zero.

## Fix the retarded function

Consider a level of energy zero with two wide-band contributions to its half-width. Include the first in the bare propagator and the second in a retarded self-energy:

$$
G_0^R=\frac{1}{\omega+0.5i},\qquad
\Sigma^R=-0.5i,\qquad
G^R=[(G_0^R)^{-1}-\Sigma^R]^{-1}=\frac1{\omega+i}.
$$

`dyson` calculates the resonance; `self_energy` recovers the second contribution. The constant widths are the wide-band idealization. With $D=2i\thinspace\mathrm{Im}\thinspace G^R=-2i/(1+\omega^2)$ and $f_\delta=f(\omega-\delta,T)$ at $T=0.25$, prepare

$$
G^<=-f_\delta D,\qquad G^>=(1-f_\delta)D,\qquad
G^K=G^>+G^<=\tanh[(\omega-\delta)/(2T)]D .
$$

## Expected maximum absolute residuals

Pass the **original** frequencies to `diagnose_fdt`. It tests the unshifted thermal relation $G^K=\tanh[\omega/(2T)]D$.

| Shift | $G^>-G^<-D$ | Real part of $G^K$ | Thermal relation |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 0.25 | 0 | 0 | 0.92423431 |
| 0.50 | 0 | 0 | 1.52318831 |

Zeros are up to rounding. On this grid the largest thermal mismatch occurs at $\omega=0$, with magnitude $2\tanh(\delta/2T)$. The other two identities hold for **any real** $f_\delta$.

## What did the failure establish?

These samples are inconsistent with the stated thermal reference. They are consistent with a different chemical potential: replacing `w` by `w-bias` in the diagnostic restores agreement. A failed thermal check is therefore not by itself evidence for a driven state, nor for noncausal damping. Verify the energy frame and the normalization of all three components first.
