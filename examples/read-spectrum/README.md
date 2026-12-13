# Spectral sum rules for a single orbital

The two columns of `input.dat` are the energy relative to the chemical potential and the spectral density per spin, in reciprocal units. Linear interpolation gives a triangle of height $2/3$, base 3 and centroid at $(-1+0+2)/3$. Its first two moments are consequently

$$
M_0=\int A(E)\thinspace dE=1,\qquad M_1=\int E A(E)\thinspace dE=1/3.
$$

The programs check both moments and the positivity of the spectral density before evaluating $n(T)=\int A(E)f(E,T)\thinspace dE$. The columns give $T$, $n(T)$, $M_0$ and $M_1$. At zero temperature only the occupied part of the triangle contributes, giving $n=1/3$. At $T=1/8$ the occupation increases to $0.33761352$ because the spectral density is larger just above the chemical potential than at the corresponding energies below it. The reference calculation integrates the two branches independently with mpmath.

![The shaded area is the occupation per spin at T = 1/8, marked on the thermal occupation curve.](../../docs/figures/read-spectrum.png)

Halving the peak height reduces $M_0$ to $1/2$. For solver data a deficit in $M_0$ can arise from a finite frequency cutoff, omitted poles or a mismatch of spin and spectral conventions. In particular, the second column represents $A$, rather than the signed imaginary part of $G^R$ or an integrated line weight. Treating the three ordinates as line weights would give $M_0=2/3$.
