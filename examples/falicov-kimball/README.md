# Metal, critical point and insulator in a self-consistent bath

In the half-filled spinless Falicov–Kimball model a mobile fermion sees one of two local potentials $\pm a$, $a=U/2$, with equal probability. We restrict DMFT to the homogeneous phase, suppressing charge order. The chemical potential cancels the Hartree term. For a semicircle of half-bandwidth $2t=1$ the Weiss denominator $q$ and the dynamical self-energy obey

$$
q=z-t^2G,\qquad G=\frac12\left(\frac1{q-a}+\frac1{q+a}\right),
\qquad \Sigma=q-G^{-1}=\frac{a^2}{q}.
$$

The programs solve $G=H(z-\Sigma)$ using the spectral integral $H$ of the semicircle. At $z=i\eta$, write $G=-iy$. The physical solution has $0<y<2$. Bisection avoids slow fixed-point iteration near the transition. Reconstructing the bath from the lattice propagator must give $\Delta=t^2G$. Independently, eliminating $G$ gives the cubic

$$
q^3-zq^2+(t^2-a^2)q+za^2=0 .
$$

The reference solves for $x=-iq>0$ at high precision. Below $U_c=2t$, $y$ approaches $\sqrt{t^2-a^2}/t^2$. At criticality $x\sim(\eta t^2)^{1/3}$, so $y$ tends to zero as $\eta^{1/3}$ and the apparent self-energy residue vanishes as $\eta^{2/3}$. Above the transition $x\sim\eta a^2/(a^2-t^2)$, giving a genuine pole with residue $a^2-t^2$.

![Imaginary-axis propagator and apparent self-energy residue in the homogeneous Falicov–Kimball solution. Points show the tabulated results.](../../docs/figures/falicov-kimball.png)

The columns are $U,\eta,-\mathrm{Im}\thinspace G,-\eta\thinspace\mathrm{Im}\thinspace\Sigma,-\mathrm{Im}\thinspace\Delta$. At $U=1.4$ the self-energy residue approaches $0.24$ in squared half-bandwidth units. The hybridization has no corresponding pole.
