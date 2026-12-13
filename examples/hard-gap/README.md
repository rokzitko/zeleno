# A resonant level in a two-band semiconductor

In two dimensions a parabolic band gives rise to a step in the density of states at the band edge. We consider a localized orbital hybridized with two such bands and calculate the impurity contribution to the bound state in the gap.

Each input row specifies the two band edges in eV and the density of states per eV per spin. The chemical potential is zero. The two rows define independent bands. Interpolation across the gap would introduce a spurious spectral weight of unity.

![Host DOS, solution of the pole equation in the gap and impurity spectrum. The arrows give the three impurity residues.](../../docs/figures/hard-gap.png)

A band of constant density $y$ on $[a,b]$ contributes $y\log[(z-a)/(z-b)]$ to the host Green's function, with the branch fixed by the retarded prescription. After writing and rereading the spectrum in text format, the first five output columns give the gap edges $-1,1$, total and occupied spectral weights $1$ and $1/2$, and $\mathrm{Re}\thinspace G_{\rm host}(0.5)=\log(5/9)/2$. The imaginary part vanishes throughout the open gap. The real part diverges logarithmically at either edge.

For $\epsilon_d=0$ and $V=1$ eV the impurity Green's function is $G_d(z)=1/[z-\Delta(z)]$, with $\Delta=V^2G_{\rm host}$. Particle-hole symmetry implies $\Delta(0)=0$. Since the denominator is strictly increasing in the gap, the zero at the chemical potential is unique. In units of eV,

$$
\Delta'(0)=-2V^2\int_1^2\frac{1/2}{E^2}\thinspace dE=-\frac12,
\qquad Z=\frac{1}{1-\Delta'(0)}=\frac23 .
$$

The last two columns give the position and residue of the pole of $G_d$ in $(-1,1)$. The sharp outer band edges give rise to additional bound states outside this interval. All these residues refer to the impurity orbital; adding them to the host DOS would violate the local sum rule.
