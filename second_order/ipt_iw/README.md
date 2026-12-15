# Occupation-matched IPT on the Matsubara axis

The auxiliary propagator in iterated perturbation theory (IPT) has an adjustable level. At finite temperature we fix it by requiring the auxiliary and interacting impurity to have the same occupation per spin.

![Matsubara propagator and self-energy for two levels, with the crossing of trial auxiliary and interacting occupations](result.png)

The right panel shows the matching condition for $\epsilon_d=-0.125$. Raising the auxiliary level reduces $n_0$. This also reduces the Hartree shift in the trial self-energy, and the interacting occupation $n$ increases. The dot marks the solution.

## Theory

For the [Anderson model](../README.md#model-and-conventions), let

$$
g_0(z)=[z-\epsilon_0-\Delta(z)]^{-1},\qquad n_0=-g_0(\beta^-),\qquad
P(z)=\int_0^\beta e^{z\tau}g_0(\tau)^2g_0(\beta-\tau)\thinspace d\tau
$$

at $z=i(2j+1)\pi/\beta$. The diagram $P$ excludes the factor $U^2$. We use the rational interpolation

$$
\Sigma(z)=U n_0+\frac{U^2 P(z)}{1-bP(z)},\qquad
b=\frac{\epsilon_d+U(1-n_0)-\epsilon_0}{n_0(1-n_0)},\qquad
G(z)=\frac{1}{z-\epsilon_d-\Delta(z)-\Sigma(z)} .
$$

Two constraints motivate this form:

1. **High frequency.** The endpoint values fix $P(z)\sim n_0(1-n_0)/z$. Once $n_0=n$, the self-energy therefore has the required constant $Un$ and $1/z$ coefficient $U^2n(1-n)$.
2. **Atomic limit.** With $\Delta=0$, $P(z)=n_0(1-n_0)/(z-\epsilon_0)$. The denominator shifts its pole to $\epsilon_d+U(1-n_0)$. Dyson's equation then gives $G=(1-n_0)/(z-\epsilon_d)+n_0/(z-\epsilon_d-U)$. Matching the occupation recovers the exact thermal atom.

The solver bisects $\epsilon_0=\epsilon_d+Ux$ for $0\leq x\leq1$, reducing $|n_0-n|$ below $10^{-11}$ with $n=-G(\beta^-)$. A positive mismatch calls for a higher auxiliary level. This prescription requires a resolved $0<n_0<1$. The inverse transforms use the moments $(1,\epsilon_0)$ for $g_0$ and $(1,\epsilon_d+U n_0)$ for $G$. These first moments generally differ.

## Example

From `second_order/ipt_iw/`, after [installing Zeleno](../README.md#run-and-reuse):

```sh
mkdir -p build
c++ -O3 -std=c++20 -I../../include example.cpp -o build/ipt
./build/ipt > build/cpp.dat
python example.py > build/python.dat
python plot.py
```

In [input.dat](input.dat) the columns are $D,V,U,\epsilon_d,\beta,N,N_\tau$. The semicircle has $D=1$ and $V=0.25$; $U=0.5$ and $\beta=64$. The [C++](example.cpp) and [Python](example.py) programs call `ipt(axis, ed, U)` with $N=256$ positive frequencies, their negative partners and $N_\tau=1024$ time panels. The last three [output columns](../README.md#run-and-reuse) are $n,n_0,\epsilon_0$.

## Results

At $\omega_0=\pi/64$ ([reference data](reference.dat)):

| $\epsilon_d$ | $\epsilon_0$ | $n$ | $\mathrm{Re}\thinspace G(i\omega_0)$ | $-\mathrm{Im}\thinspace G(i\omega_0)$ | $-\mathrm{Im}\thinspace\Sigma(i\omega_0)$ |
|---:|---:|---:|---:|---:|---:|
| −0.250 | 0 | 0.500000 | 0 | 4.723759 | 0.043594 |
| −0.125 | 0.038488 | 0.398493 | −1.036042 | 4.739518 | 0.033268 |

At symmetry $b=0$ and the auxiliary level coincides with the Hartree level. At $\epsilon_d=-0.125$ the matched level is below the [SOPT Hartree level](../sopt_iw/) of $0.054704$. The resulting $n$ agrees with [real-frequency IPT](../ipt_real/) within $1.3\times10^{-6}$. The occupation-matching residual is much smaller than this mesh dependence.
