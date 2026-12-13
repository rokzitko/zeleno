# Bound states outside a finite band

A level at $\epsilon_d=0$ hybridizes with amplitude $V$ to a reservoir with semicircular density $2\sqrt{D^2-E^2}/(\pi D^2)$. Where does the spectral weight go as the hybridization increases? Use $D=1$ and define $g=2V^2/D^2$. The input gives $g>1$ and the number of panels for the local continuum.

The hybridization density is $(g/\pi)\sqrt{1-E^2}$. Its `Band` needs only two equal prefactors and two powers $+1/2$. Integrating gives

$$
\Delta(z)=g\left(z-\sqrt{z^2-1}\right),\qquad
G_d(z)=\frac{1}{z-\Delta(z)} ,
$$

where the root tends to $z$ at infinity. At $E=1^+$ the denominator is $1-g$; above the band it increases strictly. Only for $g>1$ does a bound state detach. Search the open interval $(1,1+g)$ with `bound_states` and obtain its partner by reflection. Solving analytically and differentiating the denominator gives

$$
E_\pm=\pm\frac{g}{\sqrt{2g-1}},\qquad
Z_\pm=\frac{1}{1-\Delta'(E_\pm)}=\frac{g-1}{2g-1}.
$$

Squaring the pole equation without checking the sign would predict spurious states for $1/2<g<1$. At $g=1$ the propagator is that of an infinite chain: the thresholds diverge but neither carries discrete mass.

Inside the band take the imaginary part of $G_d$:

$$
A_{d,c}(E)=\frac{g\sqrt{1-E^2}}{\pi[g^2-(2g-1)E^2]} .
$$

Interpolate only the factor multiplying the square root, concentrating knots near the edges. Add the two lines to this local continuum. The output gives $g$, $E_+$, $Z_+$, continuum weight, $M_0$ and $M_2$. At $g=2.5$ the lines carry $3/8$ each, leaving only $1/4$ in the band. The high-frequency expansion gives $M_0=1$ and $M_2=V^2=g/2$. Close to detachment refine the mesh until both checks converge.
