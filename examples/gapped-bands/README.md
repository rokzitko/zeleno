# A zero-energy bath pole between two bands

Can an impurity representing a gapped lattice couple to a bath level *inside* the gap? For a noninteracting lattice in a local description the answer follows by inverting the site-diagonal resolvent. No artificial broadening is needed.

## From a zero to a pole

Run `python example.py` or compile `example.cpp`. `read_density` takes two columns of energy and density, linearly interpolated. The two central zero knots specify a whole interval of vanishing density.
The normalized DOS is $A(E)=|E|-1$ on $1<|E|<2$ and zero elsewhere.
By symmetry the first moment and $G(0)$ vanish. Hence $\Delta(z)=z-1/G(z)$. In the gap $G'(x)=-\int A(E)/(x-E)^2\thinspace dE<0$, so this zero is simple and unique. Expanding $G(z)$ about it gives $\Delta(z)=R/z+O(z)$ with

$$
R=\left[2\int_1^2\frac{E-1}{E^2}\thinspace dE\right]^{-1}
=\frac{1}{2\log 2-1}.
$$

`bath_poles` searches the represented gaps. Both programs also call `bath_pole` in the smaller bracket $(-0.5,0.5)$ to check the same root.

## Expected results

| Pole energy | Residue | Continuous bath weight |
|---:|---:|---:|
| 0 | 2.5886994496 | 0.2446338838 |

At large $z$ the coefficient of $1/z$ in $\Delta$ is the band variance $2\int_1^2 E^2(E-1)\thinspace dE=17/6$. Subtracting $R$ gives the last column. Both weights have units of energy squared; the bath density convention is $-\mathrm{Im}\thinspace\Delta^R/\pi$.

## Physical interpretation

The pole is a feature of the environment obtained by removing the local orbital. Reinserting it produces a **zero** of the local propagator, not a local bound state. A smooth plot of the bath continuum would miss most of the coupling strength here. If an interacting self-energy also has a pole at zero, its contribution must be accounted for before assigning the entire inverse residue to the bath.
