# Nonequilibrium Dyson equations

The contour Dyson equation determines the two-time Green's function for a specified bare propagator $g$ and regular, possibly nonstationary self-energy $\Sigma$. Instantaneous one-body and Hartree terms are included in $g$, since a single diagonal sample cannot represent a contour delta function. If $\Sigma$ depends on $G$, the self-consistency iteration is performed by the calling program.

`Contour(real, branch=None)` represents a scalar kernel on the forward and backward real-time branches, optionally followed by the vertical branch from $t_0$ to $t_0-i\beta$. The `real` member is a `Keldysh` table. The contours of $g$ and $\Sigma$ must coincide. The C++ implementation is in `<zeleno/contour.hpp>`.

## Initial correlations after an interaction quench

Consider the half-filled Hubbard atom in the centered convention $H=U(n_\uparrow-1/2)(n_\downarrow-1/2)$, with an abrupt change from $U_i$ to $U_f$ at $t=0$. The opposite spin is conserved. Its probability of occupation is $1/2$, but the conditional occupation of the measured spin in that sector is $f_i=1/(1+e^{\beta U_i/2})$. The initial double occupancy is $f_i/2$. Averaging over the two sectors gives

$$
G^<(t,0)=\frac{i}{2}\cos(U_ft/2)+(f_i-1/2)\sin(U_ft/2).
$$

All these preparations have $G^<(0,0)=i/2$ and the same post-quench retarded function $-i\theta(t)\cos(U_ft/2)$. The real part of $G^<(t,0)$ nevertheless distinguishes an initially attractive interaction from a repulsive one. Knowledge of the one-particle occupation and the retarded propagator is thus insufficient to determine the lesser component.

In the [interaction quench](../examples/contour/) the two conditional propagators are represented by a two-level resolvent with energies $\pm U/2$. Rotating their equal-weight sum to the first orbital changes the diagonal energies into a hopping $U/2$. Elimination of the second orbital then gives

$$
\Sigma(z,z')=\frac{U(z)}2 g_{\rm zero}(z,z')\frac{U(z')}2 .
$$

The arguments here denote contour times. Each vertex uses the coupling on its own branch. In particular a mixed component contains $U_iU_f/4$, not $U_f^2/4$. This sign matters for a change from attraction to repulsion.

![Contour for the interaction quench, dependence of the lesser component on the initial interaction and error at the final time for an initially repulsive atom.](figures/contour.png)

## Langreth rules

We denote integration with $dt$ from $t_0$ to $t_f$ by $\cdot$ and integration with $-i\thinspace d\tau$ from $0$ to $\beta$ by $\star$. The superscript $r$ indicates a real first and imaginary second argument, $l$ the reverse order, and $v$ two imaginary arguments. For `c = langreth(a,b)` the components of the contour convolution $C=A\ast B$ are

$$
\begin{aligned}
C^R &= A^R\cdot B^R, & C^A &= A^A\cdot B^A,\\
C^x &= A^R\cdot B^x + A^x\cdot B^A + A^r\star B^l,
& x &\in\lbrace<,>\rbrace,\\
C^r &= A^R\cdot B^r + A^r\star B^v,\\
C^l &= A^l\cdot B^A + A^v\star B^l,\\
C^v &= A^v\star B^v .
\end{aligned}
$$

For a contour consisting of two real branches the vertical integrals are absent. In the lesser and greater equations the first real integral ends at $t_1$, the second at $t_2$. The retarded integral runs from $t_2$ to $t_1$ for $t_1>t_2$ and vanishes otherwise. The composite trapezoidal rule uses the local spacings and one-sided endpoint limits, including on nonuniform meshes. A zero-length interval contributes zero; the convolution of two regular kernels has no equal-time jump.

## Imaginary and mixed components

`ImaginaryBranch(tau, right, left, vertical, minus)` supplies the initial correlations. For $n$ real times and $m$ imaginary times including $0,\beta$, give the following complex arrays in contour units:

| Input | Shape | Arguments |
|---|---|---|
| `right` | $n\times m$ | $G(t_i,t_0-i\tau_j)$ |
| `left` | $m\times n$ | $G(t_0-i\tau_i,t_j)$ |
| `vertical` | $m\times m$ | $G(t_0-i\tau_i,t_0-i\tau_j)$, plus limit for $i=j$ |
| `minus` | $m$ | Vertical diagonal from $\tau_i=\tau_j^-$ |

In C++ `TimeTable` is `std::vector<std::vector<Complex>>` with the first index selecting a row. In particular, even if $n=m$, `right` and `left` have different argument order. The [C++ atom program](../examples/contour/) constructs both arrays and the two vertical limits explicitly.

In contour units `vertical` equals $i$ times the usual imaginary-time Green's function. For an equilibrium fermion the lower triangle, including the diagonal, contains $iG_M(\tau_i-\tau_j)$, the strictly upper triangle contains $-iG_M(\beta+\tau_i-\tau_j)$ and `minus` contains $-iG_M(\beta^-)$. For bosons the periodic continuation has a positive sign. The mixed components are independent inputs; the initial occupation alone does not determine them. In a quench the initial Hamiltonian governs the vertical branch and the final Hamiltonian governs the real branches.

As a sign check, a zero-energy level at half filling has $g^<=g^r=i/2$, $g^>=g^l=-i/2$ and $g^v=-i/2$ for $\tau_i\ge\tau_j$, $+i/2$ otherwise. Its minus limit is $+i/2$. Each vertical quadrature panel takes its own interior limits at a jump. Both arguments can cross a jump at the same integration point.

## Causal propagation

`volterra(source, kernel)` takes two retarded `TwoTime` triangles and returns the solution of

$$
X^R(t,t')=B^R(t,t')+\int_{t'}^t K^R(t,s)X^R(s,t')\thinspace ds.
$$

The diagonal is the source diagonal. Each subsequent step divides by $1-(t_i-t_{i-1})K^R(t_i,t_i)/2$. A numerically singular step raises an error. For a retarded Dyson equation choose $B^R=g^R$ and $K^R=g^R\cdot\Sigma^R$.

`contour_dyson(bare, sigma)` returns the entire `Contour` solving $G=g+K\ast G$ with $K=g\ast\Sigma$. The grouping specifies the discretization: at finite mesh spacing numerical products need not be associative. The solver first finds $G^A$ by backward substitution. With a vertical branch it solves for $G^v,G^l$ using the common discretization of $1-K^v\star$ and partial pivoting. The jump of $G^v$ is that of $g^v$. Then $G^r$ and the real components follow by forward substitution, for example

$$
G^<=g^<+K^R\cdot G^<+K^<\cdot G^A+K^r\star G^l.
$$

`result.real.occupation(i)` gives the occupation, and `result.real.wigner_trace` uses the full two-time result. The lesser and greater components are propagated separately. Deviations from exchange symmetry and a nonzero imaginary part of the occupation measure discretization errors. For smooth data, simultaneous refinement of the two meshes normally gives second-order convergence. Storage scales as $(n+m)^2$ and the operation count as $(n+m)^3$.

## Dependence on memory length

Two uncorrelated half-occupied levels at zero energy are coupled by a unit hopping at time zero. Their isolated lesser and greater Green's functions are constant. Eliminating the second level gives a self-energy equal to its bare propagator times the squared hopping.

```python
import numpy as np
import zeleno as z

t = np.linspace(0., 2., 65)
half = np.full((len(t), len(t)), .5j)
g = z.Contour(z.Keldysh(t, half, -half))
sigma, cutoff = g, 1.
full = z.contour_dyson(g, sigma)
short = z.contour_dyson(g, z.truncate_memory(sigma, cutoff))
print(z.format_report(z.diagnose_memory(full, short, atol=1e-4)))
```

The maximum retarded change is $0.41003$ at indices $(64,0)$. The changes in the lesser and greater components reach $0.20502$, yet the occupation stays at $1/2$ to roundoff. In this symmetric preparation the single-particle density matrix is proportional to the identity. Monitoring only its diagonal would miss the loss of coherent propagation.

`truncate_memory` sets the real lesser and greater self-energy samples to zero for $|t_i-t_j|$ strictly greater than `cutoff`. It keeps the mixed and vertical components. This is a hard cutoff at sampled lags, including the equal-time sample even at zero cutoff. The trapezoid straddling a cutoff connects the last retained sample to the first zero. Vary the cutoff relative to the mesh and test the time discretization separately. This diagnostic uses dense storage.

`diagnose_memory` reports the maximum absolute changes of the retarded, lesser and greater functions and of the occupation, with the time indices of each maximum. A drift above tolerance is `inconclusive`. Agreement at two cutoffs does not bound the missing history. Changing the observation window in a Wigner transform is a different test: memory truncation changes the evolution itself.

## Continuum limit at fixed memory cutoff

For a [bath consisting of one coherent level](../examples/memory/) with unit hopping and both site energies zero, the retarded propagator at positive lag can be written as $G^R(s)=-ix(s)$. The full equation gives $x(s)=\cos s$. With memory restricted to $s\le1$ in the self-energy,

$$
x_c'(s)=-\int_{\max(0,s-1)}^s x_c(u)\thinspace du .
$$

Up to time one the two solutions coincide. For $1<s<2$ the difference $y=x_c-x$ solves $y''+y=\cos(s-1)$ with $y(1)=y'(1)=0$, so $y(2)=\sin(1)/2$. The cutoff error is finite even on an exact time grid.

![The two trajectories separate once the lag exceeds the memory cutoff. The maximum drift tends to a finite limit as the time step decreases.](figures/memory.png)

| Parameter or approximation | Quantity compared | Observed behavior |
|---|---|---|
| Real and imaginary spacings in the atom | Error in $G^<(1.7,0)$ | $4.33\times10^{-4}$ to $2.71\times10^{-5}$ from 16 to 64 intervals |
| Presence of the initial branch in the atom | Same error without the branch | Approaches 0.27683 |
| Bath memory at final time 2 | Maximum change in $G^R$ | Approaches 0.42074 for cutoff one |
| [Wigner observation length](../examples/wigner/) in the interacting dimer | Transform at $\omega=0.37$ | Change of about 0.109 for lags 1 versus 1.5 |

These are separate model calculations. Only the first error should disappear with time-step refinement. The last comparison can be made from one stored trajectory; the two preceding comparisons require solving the equation again.
