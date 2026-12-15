# Compressing a flat bath to a specified accuracy

For a unit-mass flat band on $[-1,1]$, the two target observables are known: $G(i)=-i\pi/4$ and $n(T)=1/2$ at $T=1/2$. All energies are in half-bandwidth units. The same numerical tolerance is imposed separately on $G$ and $n$.

The chosen tolerances give $N=1,2,4$ equal bins. Their centers are $e_j=-1+(2j+1)/N$, $0\le j<N$. Each has mass $1/N$ and second central moment $1/(3N^3)$. Thus the approximation is $G_N(i)=-(i/N)\sum_j(1+e_j^2)^{-1}$. The occupation is exact by symmetry even though its error bound is nonzero.

The reference columns are tolerance, $N$, the two absolute bounds below, and $|G_N(i)+i\pi/4|$:

$$
B_G=\sum_j\frac{1}{3N^3(1+e_j^2)\sqrt{1+\max(0,|e_j|-1/N)^2}},
\qquad B_n=\frac{1}{9\sqrt{3}N^2}.
$$

The bounds apply to these particular targets. To resolve a lower temperature, include the new first Matsubara point $i\pi T$ and recompute the bath.

![Centroid errors for uniform subdivisions, with symbols at the three adaptive results. Symmetry fixes the occupation exactly.](../../docs/figures/controlled-bath.png)
