# Four diagrams for one fermion level

Use the bare level $G(z)=1/(z-E)$ for each spin. The input specifies $E$, a local repulsion $U$, an oscillator energy $\Omega>0$ and the temperature $T$. Write $p=f(E)$ and $n=(e^{\Omega/T}-1)^{-1}$.

The occupation of a given spin is conserved. Its retarded density commutator vanishes identically, but its variance $p(1-p)$ gives a static Matsubara bubble $p(1-p)/T$. The program checks this against a direct frequency sum. In contrast, an ordered pair of opposite spins has excitation energy $2E$ and commutator residue $(1-p)^2-p^2=1-2p$ for the nonzero $E$ used here.

The dynamic second-order self-energy has just one pole, at $E+E-E=E$. The two time orderings give $U^2[p^2(1-p)+(1-p)^2p]=U^2p(1-p)$. No Hartree shift is included. This is the bare second-order diagram, not a resummation of the interacting atom.

For a displacement propagator with residues $+1,-1$ at $+\Omega,-\Omega$, respectively, the mixed diagram at unit coupling has lines at $E-\Omega$ and $E+\Omega$ with weights $n+p$ and $n+1-p$. At low temperature only the upper line survives for $E>0$.

The columns are $T$, the static variance, the pair residue, the integrated second-order weight and the two oscillator sideband weights in increasing energy order.

![Temperature dependence for the level at E = 0.5 and oscillator energy 1. The second-order weight is four times the static variance.](../../docs/figures/local-diagrams.png)
