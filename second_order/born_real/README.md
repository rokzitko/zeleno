# Self-consistent second Born on the real axis

The interacting spectrum sets the phase space for scattering. In the second-Born approximation this scattering in turn determines the spectrum through Dyson's equation. Both the damping and the Hartree shift must reach a fixed point.

![Dressed impurity spectra, self-energy damping and convergence of the second-Born iteration](result.png)

The two levels have nearly identical convergence rates. The dotted line in the last panel marks the tolerance in energy units. The spectra are evaluated at $\eta=0$.

## Theory

For the [paramagnetic Anderson model](../README.md#model-and-conventions) at iteration $k$,

$$
G_k^R(\omega)=[\omega+i0^+-\epsilon_d-\Delta^R(\omega)-\Sigma_k^R(\omega)]^{-1},
\qquad A_k=-\mathrm{Im}\thinspace G_k^R/\pi,\qquad n_k=\int A_k(E) f(E)\thinspace dE .
$$

Separate the occupied and empty parts of the **dressed** spectrum per spin, $p_k=A_k f$ and $q_k=A_k(1-f)$. Reflection, $\widetilde q_k(E)=q_k(-E)$, accounts for the reversed internal line. Two [scattering channels](../README.md#one-diagram-two-evaluations) give the target self-energy

$$
\rho_k=U^2(p_k\ast p_k\ast\widetilde q_k+q_k\ast q_k\ast\widetilde p_k),\qquad
F_k(z)=U n_k+\int\frac{\rho_k(E)}{z-E}\thinspace dE .
$$

With normalized spectra, $\int\rho_k\thinspace dE=U^2n_k(1-n_k)$. A nonnegative $\rho_k$ implies $\mathrm{Im}\thinspace F_k^R\leq0$. Linear mixing of causal self-energies with $0<\alpha\leq1$ preserves this sign.

Initialize $\Sigma_1$ with the self-consistent Hartree shift. For $h_k=\Sigma_k(\infty)$, stop when

$$
\max\left(|U n_k-h_k|,\ \max_j |F_k^R(\omega_j)-\Sigma_k^R(\omega_j)|\right)\leq10^{-9}.
$$

Otherwise use $\Sigma_{k+1}=(1-\alpha)\Sigma_k+\alpha F_k$, including its static term. The default `born` arguments are `mixing=0.4`, `tol=1e-9` and `max_iter=150`. The residual is evaluated before mixing. Exceeding the iteration limit raises an error.

## Example

From `second_order/born_real/`, after [installing Zeleno](../README.md#run-and-reuse):

```sh
mkdir -p build
c++ -O3 -std=c++20 -I../../include example.cpp -o build/born
./build/born > build/cpp.dat
python example.py > build/python.dat
python plot.py
```

The [input](input.dat) columns are $D,V,U,\epsilon_d,\beta,W,m$. The [C++](example.cpp) and [Python](example.py) programs call `born(axis, ed, U)` with a semicircular bath, $D=1$, $V=0.25$, $U=0.5$ and $\beta=64$. Each iteration uses $m=1024$ positive frequencies, their negatives and zero. The convolution of spectra on $[-W,W]$ with $W=4$ extends to $\pm12$. `TransformPlan` evaluates the full dispersion integral before the next Dyson step on $[-4,4]$.

Unlike the first Hartree spectrum, the iterated spectrum can carry weight beyond the bath edges. Check the [spectral mass and cutoff](../README.md#resolution-and-validity) even when the iteration residual is small. Only resolved continua are supported.

## Results

At $\omega=0$ ([reference rows](reference.dat)):

| $\epsilon_d$ | $n$ | $\mathrm{Re}\thinspace\Sigma^R(0)$ | $-\mathrm{Im}\thinspace\Sigma^R(0)$ | $A(0)$ | Steps |
|---:|---:|---:|---:|---:|---:|
| −0.250 | 0.500000 | 0.250000 | 0.009354 | 2.369195 | 38 |
| −0.125 | 0.388661 | 0.169715 | 0.007774 | 2.153171 | 38 |

At symmetry the zero-frequency damping falls from the [Hartree-line value](../sopt_real/) of $0.013517$ to $0.009354$. The central peak consequently rises from $2.29798$ to $2.36919$ in inverse energy units. The two integrated spectral weights are $1.0000052$ and $1.0000031$. The [Matsubara calculation](../born_iw/) gives $n=0.388663$ for the asymmetric impurity.
