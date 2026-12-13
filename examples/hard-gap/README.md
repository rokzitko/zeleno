# A resonant level in a two-band semiconductor

In a two-dimensional effective-mass model the density jumps at a parabolic band edge. If a local orbital hybridizes with both bands, how much of the orbital survives as a sharp line inside the gap?

Each input row gives the lower and upper energy in eV and a constant density per eV for one spin. The chemical potential is zero. Keep the two rows as **different bands**. Connecting the four endpoints in one table would insert a rectangle of area one in the gap.

For a band on $[a,b]$ with density $y$, integration gives $y\log[(z-a)/(z-b)]$ with the branch fixed by the retarded limit. After a lossless text round trip, the first five columns give the gap boundaries $-1,1$, total host mass one, occupied mass $1/2$ and $\mathrm{Re}\thinspace G_{\rm host}(0.5)=\log(5/9)/2$. The imaginary part vanishes throughout the open gap. The real part diverges logarithmically at each edge; use interior points for the check.

Set $\epsilon_d=0$ and $V=1$ eV. The hybridization is $\Delta=V^2G_{\rm host}$, and the impurity propagator is $G_d(z)=1/[z-\Delta(z)]$. Symmetry gives $\Delta(0)=0$. In the gap the denominator increases strictly, so there is just one root. With energies in eV,

$$
\Delta'(0)=-2V^2\int_1^2\frac{1/2}{E^2}\thinspace dE=-\frac12,
\qquad Z=\frac{1}{1-\Delta'(0)}=\frac23 .
$$

The last columns give the energy and residue of this **impurity** state. The search covers only $(-1,1)$. Sharp outer edges also produce exterior poles. Adding the impurity line to the host DOS would mix two different local observables.
