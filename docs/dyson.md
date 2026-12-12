# Dyson equations and hybridization

Use one orthonormal basis for all propagators and correlators. At each frequency the scalar routines take complex numbers; the Eigen routines take square matrices of the same size. No routine clips a damping rate or changes the input data.

## Extracting the self-energy

For the same one-particle Hamiltonian and bath, let $G_0$ denote the propagator without the local interaction and $G$ the interacting propagator. Dyson's equation gives

$$
G=(G_0^{-1}-\Sigma)^{-1},\qquad \Sigma=G_0^{-1}-G^{-1}.
$$

`dyson(g0, sigma)` and `self_energy(g0, g)` return a `DysonResult` with `value` and `cancellation`. With Eigen, `matrix_dyson(g0, sigma)` solves $(I-G_0\Sigma)G=G_0$. The inverse calculation `matrix_self_energy(g0, g)` avoids subtracting two separately computed inverses. Multiply the second equation on the left by $G_0$ and on the right by $G$:

$$
G_0\Sigma G=G-G_0 .
$$

First solve $G_0 X=G-G_0$, then solve $G^{\mathsf{T}}\Sigma^{\mathsf{T}}=X^{\mathsf{T}}$. Reversing the matrix order gives a different result. Subtracting nearly equal measured propagators can still amplify their errors.

## Symmetric equation-of-motion estimator

Let $d_i$ annihilate an impurity fermion in orbital $i$, including spin in the index when appropriate. Define $q_i=[d_i,H_{\mathrm{int}}]$. Write $G_{ab}$ for the matrix of Green functions of $a_i$ and $b_j^\dagger$, with the same frequency and thermal convention in every block. The required correlators are

$$
G=G_{dd},\quad F_l=G_{qd},\quad F_r=G_{dq},\quad C=G_{qq},\qquad
(\Sigma_H)_{ij}=\langle\lbrace q_i,d_j^\dagger\rbrace\rangle .
$$

The equations of motion give $F_l=\Sigma G$, $F_r=G\Sigma$ and $F_lG_0^{-1}=\Sigma_H+C$. Inserting $G_0^{-1}=G^{-1}+\Sigma$ gives

$$
\Sigma=\Sigma_H+C-F_lG^{-1}F_r .
$$

For the NRG estimator see F. B. Kugler, [Phys. Rev. B **105**, 245132 (2022)](https://doi.org/10.1103/PhysRevB.105.245132). Include the interaction coefficients in $q_i$ exactly once. For example, for $U n_\uparrow n_\downarrow$ one has $q_\uparrow=U n_\downarrow d_\uparrow$ and $(\Sigma_H)_{\uparrow\uparrow}=U\langle n_\downarrow\rangle$.

`improved_self_energy(hartree, g, left, right, irreducible)` returns a scalar complex number. Its last argument is the **full** correlator $C$, before subtraction.

`matrix_improved_self_energy(hartree, g, left, right, composite)` solves $GX=F_r$ and subtracts $F_lX$. At a fixed retarded frequency $F_r$ need not equal $F_l$ or $F_l^\dagger$. Keep both correlators. The static and dynamic contributions are summed with compensation, which cannot restore precision already lost in a measured correlator.

## From a local Green function to a bath

For a normal-state impurity with local one-particle Hamiltonian $h$, chemical potential $\mu$ and complex frequency $\nu$, define

$$
\zeta=(\nu+\mu)I-h-\Sigma(\nu),\qquad \Delta(\nu)=\zeta-G(\nu)^{-1}.
$$

`hybridization(zeta, g)` and `matrix_hybridization(zeta, g)` take the **assembled** $\zeta$. For a Nambu basis assemble the particle and hole blocks with the appropriate chemical-potential signs. The output is the complex $\Delta$; the retarded scalar damping is $-\mathrm{Im}\thinspace\Delta^R$, without a factor of $1/\pi$.

At large $|\nu|$, subtracting two terms of order $\nu$ to obtain a bath of order $1/\nu$ loses precision. If lattice data are available, use weighted resolvents instead.

### Single band

`lattice_hybridization(dos, z, normalization_tolerance=1e-10)` takes a `Spectrum` representing a real, nonnegative density of states per orbital and spin. Here $z=\nu+\mu-\Sigma(\nu)$ is the argument of the DOS Hilbert transform. **Do not subtract the band center from this argument.** The function requires positive mass $M_0$ with $|M_0-1|$ within the absolute tolerance and uses normalized averages over the supplied measure. It leaves the spectrum unchanged.

Let $m=\langle E\rangle$ and $G=\langle 1/(z-E)\rangle$. For numerical accuracy choose a real origin $c$ close to $m$ and form

$$
F=\left\langle\frac{E-c}{z-E}\right\rangle,\qquad
Q=\left\langle\frac{(E-c)^2}{z-E}\right\rangle .
$$

Since $F=(z-c)G-1$ and $Q=(z-c)F-(m-c)$, the bath satisfies

$$
\Delta=z-m-\frac{1}{G}
=\frac{F}{G}-(m-c)=Q-\frac{F^2}{G}.
$$

Zeleno centers the weights inside the integrals, retaining the small residual mean $\langle E-c\rangle$. It selects the weighted expression with the smaller cancellation factor. For a centered band with $m=c=0$, the ratio is simply $H_1/H_0$. The leading term at large $z$ is the band variance divided by $z$.

### Several orbitals

Write the lattice Hamiltonian as $h+T_k$, with $\langle T_k\rangle_k=0$. Assume a local self-energy and a normalized momentum average in a common orbital basis. With $G_k=(\zeta-T_k)^{-1}$, accumulate four matrices on the same mesh:

$$
G=\langle G_k\rangle_k,\quad L=\langle T_kG_k\rangle_k,\quad
R=\langle G_kT_k\rangle_k,\quad Q=\langle T_kG_kT_k\rangle_k .
$$

From $L=\zeta G-I$, $R=G\zeta-I$ and $Q=L\zeta$ it follows that

$$
\Delta=Q-LG^{-1}R .
$$

`matrix_lattice_hybridization(g, left, right, second)` takes these four averages in order. The combination is invariant under replacing $T_k$ in all numerators by $T_k+B$ for a constant matrix $B$, even when $B$ and $G_k$ do not commute. Centering the hopping reduces cancellation. In particular $Q$ involves $T_k$ on **both** sides of $G_k$.

These formulas require invertible local $G$. A zero of $G$ can signal a bath pole. The routines raise an exception at a singular solve; they do not prescribe a pole weight or add an imaginary regulator.
