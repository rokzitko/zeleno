# From a flat bath to a finite chain

How much does a two-site approximation depend on the order of discretization and truncation? The input specifies half-bandwidth $D=1$, logarithmic ratio $\Lambda=2$ and the number $N$ of positive interior edges. The density is $1/(2D)$ per spin. Multiplying the resolvent by $V^2$ would give a hybridization for energy-independent coupling $V$.

## Logarithmic bins

Use the positive edges $D,D/\Lambda,\ldots,D/\Lambda^N,0$ and their reflections. A positive bin of width $h_j$ is replaced by a level at its midpoint $e_j$ with residue $h_j/(2D)$. Its partner is at $-e_j$. For this star of independent bath levels,

$$
W_1=\sum_j\frac{h_j^2}{4D},\qquad
\mathrm{Im}\thinspace G_{\rm star}(i)=-\sum_j\frac{h_j/D}{1+e_j^2}.
$$

The sums run over positive bins. The first expression integrates the distance of each energy to its bin midpoint, with the original density. Further grouping lines within spans of $D/2$ conserves mass and mean energy but generally changes higher moments.

![Positive and negative bin weights for three interior edges per side. The full chain reproduces the discrete bath. The two shorter approximations start from different second moments.](../../docs/figures/bath-chain.png)

## Two ways to obtain two sites

The full Jacobi chain gives the same local resolvent as the star. Cutting it after the first bond leaves two zero onsite energies and hopping $t_0=\sqrt{M_2}$ with $M_2=\sum_j h_j e_j^2/D$. Thus $\mathrm{Im}\thinspace G_2(i)=-1/(1+M_2)$. Gaussian quadrature applied directly to the **continuum** instead uses $M_2=D^2/3$ and reproduces all moments through order three.

The columns are $N$, $W_1$, and the imaginary parts at $i$ for the full chain, the truncated chain and the two-node Gaussian rule. For $N=3$ these values are $3$, $0.0859375$, $-0.7844464$, $-0.7568367$ and $-0.75$. The exact continuum gives $-\pi/4$. Increasing $N$ resolves smaller energies but leaves the outermost bin unchanged.
