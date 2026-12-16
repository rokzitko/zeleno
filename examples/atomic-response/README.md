# Double occupancy and the particle-hole bubble of an atom

The inputs are the repulsion $U$ and inverse temperature $\beta$. In the basis $|0\rangle,|\uparrow\rangle,|\downarrow\rangle,|\uparrow\downarrow\rangle$ the grand Hamiltonian $U n_\uparrow n_\downarrow-(U/2)(n_\uparrow+n_\downarrow)$ has energies $0,-a,-a,0$, with $a=U/2$. Define $|\uparrow\downarrow\rangle=d_\uparrow^\dagger d_\downarrow^\dagger|0\rangle$. Both nonzero entries of $d_\uparrow$ are then $+1$.

## Two ways of measuring double occupancy

The Lehmann weights at $\pm a$ are both $1/2$. Here the bare inverse is $z+a$, so $\Sigma(z)=a+a^2/z$ **includes** the Hartree term. For one spin, $\Sigma G=U/[2(z-a)]$. At $0^-$ the Matsubara sum of this product gives $U D$, where $D=\langle n_\uparrow n_\downarrow\rangle$. Independently, the four Boltzmann weights give $D=1/[2(1+e^{\beta a})]$. The programs also integrate $(E+a)f(E)$ against the spectrum: only the upper line contributes.

`audit_impurity` compares the Matsubara interaction energy with the partition-function result, including the static part of the self-energy in the product. The occupation supplied as a reference is fixed by particle-hole symmetry. The programs mark the check of this input against half filling as imposed. The independent integral over the Lehmann transitions must still give the same occupation.

## Excitation energies

Write $p=f(a)$. The static, one-spin bubble and the weight for promoting a particle across the gap are

$$
-\frac{1}{\beta}\sum_n G(i\omega_n)^2
=\frac{\beta p(1-p)}{2}+\frac{1-2p}{2U},\qquad
W(+U)=\frac{(1-p)^2}{4}.
$$

The first term comes from pairs of equal energies, the second from different energies. Convolving the reflected occupied spectrum with the empty spectrum gives transfer energies $-U,0,U$; the reverse transition has weight $p^2/4$. These are independent particle-hole pairs built from the interacting propagator. The full density response would require a vertex: the total charge of the isolated atom is conserved.

![Thermal suppression of double occupancy and the two terms in the static bubble at U = 2. Symbols show the reference values of the total observables.](../../docs/figures/atomic-response.png)

The columns are $\beta$, $n_\uparrow$, $D$, the static bubble and $W(+U)$. At $U=2$ and $\beta=12$, $n_\uparrow=1/2$ and $D=3.07209\times10^{-6}$, while the bubble is already close to its zero-temperature limit $1/(2U)=1/4$.
