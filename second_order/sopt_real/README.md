# Hartree-reference SOPT on the real axis

The second-order scattering term changes both the width and position of the impurity resonance. For the asymmetric level below, the real part of this term brings the resonance closer to the Fermi energy.

![Spectral density and damping for two impurity levels; Hartree and SOPT spectra for the asymmetric level](result.png)

The right panel compares the Hartree input and SOPT output at $\epsilon_d=-0.125$. The curves are retarded boundary values with no added broadening.

## Theory

Use the [paramagnetic Anderson model](../README.md#model-and-conventions). For $z=\omega+i0^+$, solve for the Hartree occupation per spin:

$$
g_H(z)=[z-\epsilon_d-U n_H-\Delta(z)]^{-1},\qquad
a(E)=-\mathrm{Im}\thinspace g_H^R(E)/\pi,\qquad n_H=\int a(E)f(E)\thinspace dE .
$$

Here $f(E)=1/(e^{\beta E}+1)$. Once the occupation mismatch is below $10^{-11}$, keep $g_H$ fixed. The second-order self-energy has two scattering channels. With $a_i=a(E_i)$ and $f_i=f(E_i)$,

$$
\Sigma(z)=U n_H+U^2\int dE_1\thinspace dE_2\thinspace dE_3\thinspace
\frac{a_1a_2a_3[(1-f_1)(1-f_2)f_3+f_1 f_2(1-f_3)]}
{z-E_1-E_2+E_3}.
$$

At $T=0$ the first term describes two particles above the Fermi surface and one hole below it; the second describes two holes and one particle. The energy of the third line enters with the opposite sign. Each channel becomes two [linear convolutions](../README.md#one-diagram-two-evaluations) with the third array reversed. `TransformPlan` evaluates the retarded transform of their sum, including the dispersive real part.

Finally $G=[z-\epsilon_d-\Delta-\Sigma]^{-1}$ and $A=-\mathrm{Im}\thinspace G^R/\pi$. The dynamic self-energy carries integrated weight $U^2 n_H(1-n_H)$, even when the occupation computed from $A$ differs from $n_H$.

## Example

From `second_order/sopt_real/`, after [installing Zeleno](../README.md#run-and-reuse):

```sh
mkdir -p build
c++ -O3 -std=c++20 -I../../include example.cpp -o build/sopt
./build/sopt > build/cpp.dat
python example.py > build/python.dat
python plot.py
```

The [input](input.dat) columns are $D,V,U,\epsilon_d,\beta,W,m$. With a semicircular bath, $D=1$, $V=0.25$, $U=0.5$ and $\beta=64$, the [C++](example.cpp) and [Python](example.py) programs call `sopt(axis, ed, U)` on $\omega_j=jW/m$, $-m\leq j\leq m$. Here $W=4$, $m=1024$ and the spacing is $1/256$. The convolution extends to $\pm3W$ before evaluation on the original mesh. The occupation uses $1/2+\int A(E)[f(E)-1/2]\thinspace dE$ to preserve symmetry. Both spectra must be resolved continua; check the [weight and cutoff conditions](../README.md#resolution-and-validity).

## Results

At the zero-frequency row of each [output block](reference.dat):

| $\epsilon_d$ | $n_H$ | $n$ | $\mathrm{Re}\thinspace\Sigma^R(0)$ | $-\mathrm{Im}\thinspace\Sigma^R(0)$ | $A(0)$ |
|---:|---:|---:|---:|---:|---:|
| −0.250 | 0.500000 | 0.500000 | 0.250000 | 0.013517 | 2.297981 |
| −0.125 | 0.359408 | 0.440049 | 0.139894 | 0.008806 | 2.349773 |

At symmetry the real shift cancels the bare level, so $A(0)=1/[\pi(\Gamma-\mathrm{Im}\thinspace\Sigma^R(0))]$ with $\Gamma=0.125$. The finite-temperature damping reduces the peak height below $1/(\pi\Gamma)$. Away from symmetry the Hartree level is $0.054704$, while $\epsilon_d+\mathrm{Re}\thinspace\Sigma^R(0)=0.014894$. The final occupation agrees with the [Matsubara calculation](../sopt_iw/) to within $5.1\times10^{-6}$.
