# A bath pole at a local spectral line

Install with Eigen and run `python example.py`. Two impurity orbitals have hopping
$h_{01}=iJ$. Only the first couples to a bath orbital, with real amplitude $V$.
All site energies vanish. Each input row gives $J$ and $V$.

The three levels are $0$ and $\pm\sqrt{J^2+V^2}$. The local pole at zero has
weight $V^2/(J^2+V^2)$ in orbital 1, while $G_{00}$ vanishes there.
Inverting just $G_{00}$ would assign the weight $J^2+V^2$ to the bath:
it treats orbital 1 as part of the environment. Keeping both impurity
orbitals gives $\Delta_{00}(z)=V^2/z$ and no other bath matrix elements.

The output compares the local weight at zero, the scalar inverse residue
and the matrix bath residue $R_{00}$.
