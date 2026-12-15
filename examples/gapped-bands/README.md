# A zero-energy bath pole between two bands

In a local description of a noninteracting insulator the effective bath may have a discrete level within the lattice gap. Its energy and coupling follow from the zero and slope of the site-diagonal resolvent evaluated without broadening.

## From a zero to a pole

The two input columns specify energy and density. In the linear interpolation used by `read_density` the two central zero values delimit an interval of vanishing density.
The normalized DOS is $A(E)=|E|-1$ on $1<|E|<2$ and zero elsewhere.
By symmetry the first moment and $G(0)$ vanish. Hence $\Delta(z)=z-1/G(z)$. In the gap $G'(x)=-\int A(E)/(x-E)^2\thinspace dE<0$, so this zero is simple and unique. Expanding $G(z)$ about it gives $\Delta(z)=R/z+O(z)$ with

$$
R=\left[2\int_1^2\frac{E-1}{E^2}\thinspace dE\right]^{-1}
=\frac{1}{2\log 2-1}.
$$

`bath_poles` searches the represented gaps. Both programs also call `bath_pole` in the smaller bracket $(-0.5,0.5)$ to check the same root.

To keep both contributions, construct `delta = z - G.inverse()` and call `delta.decompose(grid)`. The calculation interpolates $A(E)/|G^R(E)|^2$ separately on each band and keeps the central pole as an integrated weight. The input spacing $1/1024$ in this step gives a total bath weight about $1.4\times10^{-5}$ below the variance; the abrupt outer edges give slow logarithmic convergence. The root and residue do not depend on this output spacing.

`decompose_adaptive()` instead selects a mesh from the inverse density. With the default tolerances the integrated weight differs from the second DOS moment by about $1.2\times10^{-6}$ and the largest error in $\Delta$ at $i/2$ and $i$ is $3.7\times10^{-7}$. Refining the resulting linear table adds no new information. In contrast, the input DOS itself needs just four knots: after resampling on the uniform grid, `simplify()` removes all redundant points while retaining the gap.

![The local DOS vanishes throughout the gap. The zero of the propagator at its center gives a pole in the bath spectrum.](../../docs/figures/gapped-bands.png)

## Expected results

| Pole energy | Residue | Continuous bath weight |
|---:|---:|---:|
| 0 | 2.5886994496 | 0.2446338838 |

At large $z$ the coefficient of $1/z$ in $\Delta$ is the band variance $2\int_1^2 E^2(E-1)\thinspace dE=17/6$. Subtracting $R$ gives the last column. Both weights have units of energy squared; the bath density convention is $-\mathrm{Im}\thinspace\Delta^R/\pi$.

## Physical interpretation

The pole belongs to the environment obtained by removing the local orbital. Reinserting the orbital produces a zero of the local propagator rather than a local bound state. In this example the discrete pole accounts for most of the hybridization weight. For an interacting problem, any coincident self-energy pole must be subtracted before assigning the inverse residue to the bath.
