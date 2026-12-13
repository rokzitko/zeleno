# Bound states outside a finite band

Consider a level at $\epsilon_d=0$ coupled by a hopping matrix element $V$ to a reservoir with semicircular DOS $2\sqrt{D^2-E^2}/(\pi D^2)$. We calculate the transfer of spectral weight from the continuum to the bound states as a function of $g=2V^2/D^2$. The input specifies $g>1$ and the number of integration intervals for the local continuum. We set $D=1$.

The spectral density of the hybridization function is $(g/\pi)\sqrt{1-E^2}$. Its `Band` representation has exponents $+1/2$ at both edges and a constant prefactor specified by its two endpoint values. Spectral integration gives

$$
\Delta(z)=g\left(z-\sqrt{z^2-1}\right),\qquad
G_d(z)=\frac{1}{z-\Delta(z)} ,
$$

where the square root is asymptotic to $z$ at infinity. The denominator equals $1-g$ at $E=1^+$ and increases monotonically above the band. A bound state therefore exists only for $g>1$. The numerical search with `bound_states` is restricted to $(1,1+g)$; the second pole follows by particle-hole symmetry. Solving the pole equation and differentiating the denominator yields

$$
E_\pm=\pm\frac{g}{\sqrt{2g-1}},\qquad
Z_\pm=\frac{1}{1-\Delta'(E_\pm)}=\frac{g-1}{2g-1}.
$$

Squaring the pole equation introduces spurious solutions for $1/2<g<1$ unless the sign of the square root is retained. At $g=1$ the propagator reduces to that of an infinite chain. The threshold singularities are integrable and carry no discrete weight.

![Two poles detach from the band at unit coupling. The dots mark the continuum weights for the two input couplings.](../../docs/figures/bound-level.png)

The spectral map uses $\eta=0.0125D$ for display. The partition of the weight follows from the unbroadened residues: above threshold the continuum fraction is $1-2Z_+=1/(2g-1)$.

Within the band, the imaginary part of $G_d$ determines the local continuum:

$$
A_{d,c}(E)=\frac{g\sqrt{1-E^2}}{\pi[g^2-(2g-1)E^2]} .
$$

The mesh is denser near the band edges, where the prefactor of the square root varies most rapidly. The output columns are $g$, $E_+$, $Z_+$, the continuum weight, $M_0$ and $M_2$. At $g=2.5$ each pole carries weight $3/8$, leaving $1/4$ in the continuum. The high-frequency expansion gives $M_0=1$ and $M_2=V^2=g/2$ for the complete spectrum. Both sum rules are sensitive tests of mesh convergence near $g=1$.
