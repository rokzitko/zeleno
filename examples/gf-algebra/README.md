# From a Dyson denominator to a spectrum and back

Can the original bath be recovered from the local propagator alone? For a noninteracting impurity coupled to a single bath orbital, its energy and coupling are encoded in a zero and a slope of the local Green's function.

## Forward problem

The input row gives the impurity energy $\epsilon_d=-1/2$, bath energy $\epsilon_b=1/2$ and squared hopping $V^2=3/4$. The local resolvent is

$$
G(z)=\left(z-\epsilon_d-\frac{V^2}{z-\epsilon_b}\right)^{-1}
=\frac{z-1/2}{z^2-1}
=\frac{3/4}{z+1}+\frac{1/4}{z-1}.
$$

Build `delta = v2/(z-eb)` and `G = (z-ed-delta).inverse()`. This defines the function before choosing frequencies. The programs compare its values on two meshes with $G(i\pi/8)$ and $G(0.125i)$, respectively. `G.decompose()` obtains the two eigenenergies and local weights from the Dyson denominator without broadening. These are the first two rows of the reference table.

![Poles of G at minus and plus one, its zero at one half, and the negative residue of the inverse.](../../docs/figures/gf-algebra.png)

## Inverse problem

Use the reconstructed spectrum as input to a second inversion. The zero at $1/2$ becomes a pole of $G^{-1}$ with residue $1/G'(1/2)=-3/4$. Subtracting the inverse from $z-\epsilon_d$ gives $\Delta$ with positive residue $3/4$. The last row gives this energy and residue, which has units of energy squared. `bath.high_frequency(1)` gives the coefficients of $z$, $1$ and $1/z$: $0,0,3/4$. The last is independently the variance of the two local lines.
