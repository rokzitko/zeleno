# Nonequilibrium Dyson equations

Use `Contour(real, branch=None)` for a scalar kernel on the forward and backward real-time branches, optionally followed by the vertical branch from $t_0$ to $t_0-i\beta$. The `real` member is a `Keldysh` table. Supply the free propagator $g$ and a **regular**, possibly nonstationary self-energy $\Sigma$ on matching contours. Incorporate instantaneous one-body and Hartree terms into $g$; a discrete sample on the diagonal does not represent a contour delta function. The routines solve the integral equation for a supplied self-energy. Any self-consistency iteration belongs to the calling calculation. In C++ include `<zeleno/contour.hpp>`.

## Langreth rules

Write $\cdot$ for integration with $dt$ from $t_0$ to $t_f$ and $\star$ for integration with $-i\thinspace d\tau$ from $0$ to $\beta$. Use $r$ for a real first and imaginary second argument, $l$ for the reverse order, and $v$ for two imaginary arguments. For `c = langreth(a,b)` the components of the contour convolution $C=A*B$ are

$$
\begin{aligned}
C^R &= A^R\cdot B^R, & C^A &= A^A\cdot B^A,\\
C^x &= A^R\cdot B^x + A^x\cdot B^A + A^r\star B^l,
& x &\in\{<,>\},\\
C^r &= A^R\cdot B^r + A^r\star B^v,\\
C^l &= A^l\cdot B^A + A^v\star B^l,\\
C^v &= A^v\star B^v .
\end{aligned}
$$

With just two real branches omit every vertical integral. In the lesser and greater equations the first real integral ends at $t_1$, the second at $t_2$. The retarded integral runs from $t_2$ to $t_1$ for $t_1>t_2$ and vanishes otherwise. Composite trapezoids use the actual spacings and one-sided endpoint limits, including on nonuniform meshes. In particular a zero-length interval contributes zero; the convolution of two regular kernels has no equal-time jump.

## Imaginary and mixed components

`ImaginaryBranch(tau, right, left, vertical, minus)` supplies the initial correlations. For $n$ real times and $m$ imaginary times including $0,\beta$, give the following complex arrays in contour units:

| Input | Shape | Arguments |
|---|---|---|
| `right` | $n\times m$ | $G(t_i,t_0-i\tau_j)$ |
| `left` | $m\times n$ | $G(t_0-i\tau_i,t_j)$ |
| `vertical` | $m\times m$ | $G(t_0-i\tau_i,t_0-i\tau_j)$, plus limit for $i=j$ |
| `minus` | $m$ | Vertical diagonal from $\tau_i=\tau_j^-$ |

`vertical` equals **$i$ times** the usual imaginary-time Green function. For an equilibrium fermion fill the lower triangle, including the diagonal, with $iG_M(\tau_i-\tau_j)$, the strictly upper triangle with $-iG_M(\beta+\tau_i-\tau_j)$ and `minus` with $-iG_M(\beta^-)$. For bosons use the periodic continuation without the minus sign. Supply the mixed components independently. The routines do not infer them from the initial occupation. In a quench, distinguish the initial Hamiltonian on the vertical branch from the final Hamiltonian on the real branches.

As a sign check, a zero-energy level at half filling has $g^<=g^r=i/2$, $g^>=g^l=-i/2$ and $g^v=-i/2$ for $\tau_i\ge\tau_j$, $+i/2$ otherwise. Its minus limit is $+i/2$. Each vertical quadrature panel takes its own interior limits at a jump. Both arguments can cross a jump at the same integration point.

## Causal propagation

`volterra(source, kernel)` takes two retarded `TwoTime` triangles and returns the solution of

$$
X^R(t,t')=B^R(t,t')+\int_{t'}^t K^R(t,s)X^R(s,t')\thinspace ds.
$$

The diagonal is the source diagonal. Each subsequent step divides by $1-(t_i-t_{i-1})K^R(t_i,t_i)/2$. A numerically singular step raises an error. For a retarded Dyson equation choose $B^R=g^R$ and $K^R=g^R\cdot\Sigma^R$.

`contour_dyson(bare, sigma)` returns the entire `Contour` solving $G=g+K*G$ with $K=g*\Sigma$. The grouping specifies the discretization: at finite mesh spacing numerical products need not be associative. The solver first finds $G^A$ by backward substitution. With a vertical branch it solves for $G^v,G^l$ using the common discretization of $1-K^v\star$ and partial pivoting. The jump of $G^v$ is that of $g^v$. Then $G^r$ and the real components follow by forward substitution, for example

$$
G^<=g^<+K^R\cdot G^<+K^<\cdot G^A+K^r\star G^l.
$$

`result.real.occupation(i)` gives the occupation, and `result.real.wigner_trace` uses the full two-time result. The solver propagates lesser and greater data separately. Discretization errors can violate exchange symmetry, so check the imaginary part of occupations and compare both time orderings. Refine both meshes; smooth panel data normally give second-order convergence. Storage scales as $(n+m)^2$ and work as $(n+m)^3$.

## Dependence on memory length

```python
full = z.contour_dyson(g, sigma)
short = z.contour_dyson(g, z.truncate_memory(sigma, cutoff))
print(z.format_report(z.diagnose_memory(full, short, atol=1e-4)))
```

`truncate_memory` sets the real lesser and greater self-energy samples to zero for $|t_i-t_j|$ strictly greater than `cutoff`. It keeps the mixed and vertical components. This is a hard cutoff at sampled lags, including the equal-time sample even at zero cutoff. The trapezoid straddling a cutoff connects the last retained sample to the first zero. Vary the cutoff relative to the mesh and test the time discretization separately. This diagnostic uses dense storage.

`diagnose_memory` reports the maximum absolute changes of the retarded, lesser and greater functions and of the occupation, with the time indices of each maximum. A drift above tolerance is `inconclusive`. Agreement at two cutoffs does not bound the missing history. Changing the observation window in a Wigner transform is a different test: memory truncation changes the evolution itself.
