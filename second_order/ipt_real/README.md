# Occupation-matched IPT on the real axis

At particle–hole symmetry the interpolative denominator in IPT is unity. Away from symmetry it redistributes the damping between positive and negative frequencies. The auxiliary impurity charge fixes the strength of the correction.

![Retarded spectrum and damping, with auxiliary and interacting occupations crossing at the fitted level](result.png)

The left and middle panels compare the symmetric and asymmetric impurities at the same $U$ and $T$. The right panel follows both trial occupations as the auxiliary level varies for $\epsilon_d=-0.125$.

## Theory

For a fixed hybridization $\Delta$ in the [Anderson model](../README.md#model-and-conventions), define

$$
g_0(z)=\frac{1}{z-\epsilon_0-\Delta(z)},\qquad
a_0(E)=-\frac{\mathrm{Im}\thinspace g_0^R(E)}{\pi},\qquad
n_0=\int a_0(E)f(E)\thinspace dE .
$$

The Fermi function $f$ separates the auxiliary density into $p=a_0 f$ and $q=a_0(1-f)$. With $\widetilde p(E)=p(-E)$, compute

$$
\rho_P=p\ast p\ast\widetilde q+q\ast q\ast\widetilde p,\qquad
P(z)=\int\frac{\rho_P(E)}{z-E}\thinspace dE .
$$

The two convolutions describe hole and particle scattering. At each trial level, apply the rational interpolation to the **complex** $P^R$:

$$
b=\frac{\epsilon_d+U(1-n_0)-\epsilon_0}{n_0(1-n_0)},\qquad
\Sigma^R=U n_0+\frac{U^2P^R}{1-bP^R},\qquad
G^R=[\omega+i0^+-\epsilon_d-\Delta^R-\Sigma^R]^{-1}.
$$

This $b$ has units of energy because $P$ excludes $U^2$. It enforces the [atomic pole](../ipt_iw/#theory). On a regular part of the continuum,

$$
-\mathrm{Im}\thinspace\Sigma^R=\frac{\pi U^2\rho_P}{|1-bP^R|^2}\geq0 .
$$

Set $A=-\mathrm{Im}\thinspace G^R/\pi$ and $n=\int A f\thinspace dE$ per spin. Bisect $\epsilon_0$ on $[\epsilon_d,\epsilon_d+U]$ until $|n_0-n|\leq10^{-11}$. At the solution the high-frequency coefficient is $U^2n(1-n)$. This is a finite-temperature occupation constraint; it does not impose a Friedel phase shift.

## Example

From `second_order/ipt_real/`, after [installing Zeleno](../README.md#run-and-reuse):

```sh
mkdir -p build
c++ -O3 -std=c++20 -I../../include example.cpp -o build/ipt
./build/ipt > build/cpp.dat
python example.py > build/python.dat
python plot.py
```

The [input](input.dat) columns are $D,V,U,\epsilon_d,\beta,W,m$. With $D=1$, $V=0.25$, $U=0.5$ and $\beta=64$, the [C++](example.cpp) and [Python](example.py) programs call `ipt(axis, ed, U)` at $2m+1=2049$ points on $[-4,4]$. The [full linear convolutions](../README.md#one-diagram-two-evaluations) extend to $\pm12$; `TransformPlan` evaluates their retarded transform without a finite imaginary offset. Each occupation uses the centered Fermi factor and the canonical unit weight.

The solver requires $0<n_0<1$ and [resolved continuous spectra](../README.md#resolution-and-validity). A zero of $1-bP$ in a gap may produce an isolated pole; a table of continuum samples alone cannot represent its residue.

## Results

At $\omega=0$ ([reference data](reference.dat)):

| $\epsilon_d$ | $\epsilon_0$ | $n$ | $\mathrm{Re}\thinspace\Sigma^R(0)$ | $-\mathrm{Im}\thinspace\Sigma^R(0)$ | $A(0)$ |
|---:|---:|---:|---:|---:|---:|
| −0.250 | 0 | 0.500000 | 0.250000 | 0.013517 | 2.297981 |
| −0.125 | 0.038488 | 0.398491 | 0.170034 | 0.009467 | 2.128465 |

For the asymmetric level $b=0.57267$. The damping at $\omega=+0.5$ is $0.17016$, compared with $0.06816$ at $-0.5$. At symmetry both values are $0.12062$, identical to [SOPT](../sopt_real/). The [Matsubara result](../ipt_iw/) for the asymmetric occupation is $0.398493$.
