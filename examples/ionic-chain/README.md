# Charge transfer across an insulating gap

A chain has hopping $-t$ and alternating site energies $+m$ on A and $-m$ on B. At half filling the lower band is full. How much charge remains on the higher-energy site? The input gives $m>0$ in units of $2t=1$ and the number of panels per band. Occupations are per spin.

In the reduced zone $|k|\le\pi/2$, the two eigenvalues are $\pm r_k$, with $r_k=\sqrt{m^2+\cos^2 k}$. The A-site weights are $(1\pm m/r_k)/2$. Averaging over $k$ gives the A-site density on $m<|E|<B=\sqrt{1+m^2}$:

$$
A_A(E)=\frac{|E|+m\thinspace\mathrm{sgn}(E)}
{\pi\sqrt{(E^2-m^2)(B^2-E^2)}} .
$$

The numerator removes the divergence at **one** inner edge. For $x>0$, factor $A_A(x)$ with powers $(-1/2,-1/2)$ and $A_A(-x)$ with $(+1/2,-1/2)$ on $[m,B]$. Reflect only the latter band. Reflecting the entire positive spectrum to make the lower band would erase the charge transfer. The B-site spectrum is the reflection of the finished A-site spectrum.

Columns are $m$, gap width $2m$, $n_A$, $M_0$, $M_1$ and $\mathrm{Re}\thinspace G_A(0)$. At $m=0.75$, $n_A=0.11892524$ and $n_B=1-n_A$. The independent reference integrates the occupied Bloch weight over momentum. The onsite matrix elements of the identity and Hamiltonian give $M_0=1$ and $M_1=m$. At zero frequency the momentum average of $-m/r_k^2$ gives $-1/B$.

The site average has equal weights on the two bands. Its resolvent is $z/[\sqrt{z^2-m^2}\sqrt{z^2-B^2}]$, both roots asymptotic to $z$. This is the spectrum in the introductory map. As $m$ tends to zero the gap closes and the ordinary chain DOS returns.
