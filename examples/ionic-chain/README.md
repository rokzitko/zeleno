# Sublattice occupations in the ionic chain

A staggered potential opens a gap at half filling and redistributes charge between the two sublattices. The nearest-neighbor hopping is $-t$ and the site energies are $+m$ on A and $-m$ on B. The input specifies $m>0$ in units of $2t=1$ and the number of intervals per band. Occupations are given per spin.

In the reduced zone $|k|\le\pi/2$, the two eigenvalues are $\pm r_k$, with $r_k=\sqrt{m^2+\cos^2 k}$. The A-site weights are $(1\pm m/r_k)/2$. Averaging over $k$ gives the A-site density on $m<|E|<B=\sqrt{1+m^2}$:

$$
A_A(E)=\frac{|E|+m\thinspace\mathrm{sgn}(E)}
{\pi\sqrt{(E^2-m^2)(B^2-E^2)}} .
$$

The numerator cancels the inverse-square-root singularity at the upper edge of the valence band on sublattice A. For $x\in[m,B]$ the edge exponents of $A_A(x)$ and $A_A(-x)$ are therefore $(-1/2,-1/2)$ and $(+1/2,-1/2)$, respectively. The second band is reflected to negative energies. Reflection of the full A-site spectrum gives the B-site spectrum; imposing reflection symmetry on either site separately would suppress the charge transfer.

![The two sublattices have opposite weights at the inner band edges. Increasing the staggered potential transfers charge from A to B.](../../docs/figures/ionic-chain.png)

Columns are $m$, gap width $2m$, $n_A$, $M_0$, $M_1$ and $\mathrm{Re}\thinspace G_A(0)$. At $m=0.75$, $n_A=0.11892524$ and $n_B=1-n_A$. The independent reference integrates the occupied Bloch weight over momentum. The onsite matrix elements of the identity and Hamiltonian give $M_0=1$ and $M_1=m$. At zero frequency the momentum average of $-m/r_k^2$ gives $-1/B$.

The sublattice average restores equal spectral weights in the valence and conduction bands. The corresponding Green's function, used in the introductory figure, is $z/[\sqrt{z^2-m^2}\sqrt{z^2-B^2}]$, with both roots asymptotic to $z$. In the limit $m\to0$ the gap closes and the DOS reduces to that of the uniform chain.
