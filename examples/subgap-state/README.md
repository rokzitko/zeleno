# The end state of a dimerized chain

How much weight is missing if one integrates only the continuum of a surface site? A semi-infinite chain starts with a weak hopping $t$ and alternates with $u>t$. Onsite energies vanish. The input gives $t,u$ and the number of panels per band.

Removing the end site exposes the opposite termination. Thus the two surface functions satisfy $G_A=1/(z-t^2G_B)$ and $G_B=1/(z-u^2G_A)$. Solving the quadratic with $G_A\sim1/z$ gives the hybridization density of $\Delta=t^2G_B$:

$$
A_\Delta(E)=\frac{\sqrt{(E^2-a^2)(b^2-E^2)}}{2\pi |E|},
\qquad a=u-t<|E|<b=u+t .
$$

It vanishes elsewhere. The same solution gives $A_{A,c}=A_\Delta/u^2$. Factor out the two square roots at the edges and interpolate only the remaining smooth function. Solve $E-\Delta(E)=0$ inside the gap and add its residue to this **local** continuum.

Independently, the zero mode has amplitudes proportional to $(-t/u)^j$ on every other site, starting at $j=0$. Its end-site mass is $1-(t/u)^2=0.75$. The output gives energy, residue, continuum mass and total mass. With 64 panels the latter misses unity by about $6\times10^{-8}$ from interpolation. Refine the mesh to reduce this error. Replacing the local pole by a pole of the inverse propagator would give the wrong spectrum.
