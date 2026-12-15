# Hartree-reference SOPT on the Matsubara axis

How much does the second-order diagram change the charge of a Hartree impurity? At particle–hole symmetry the charge cannot change. Moving the level up by one hybridization width makes the difference visible.

![Matsubara propagator, dynamic self-energy and the real part of the propagator before and after the second-order correction](result.png)

The dots mark the first nine positive fermionic frequencies. The right panel compares Hartree and SOPT at $\epsilon_d=-0.125$.

## Theory

Take the [Anderson model](../README.md#model-and-conventions) with repulsion $U n_\uparrow n_\downarrow$. All occupations are per spin. At $\omega_j=(2j+1)\pi/\beta$, first determine the paramagnetic Hartree solution

$$
\epsilon_H=\epsilon_d+U n_H,\qquad
g_H(z)=\frac{1}{z-\epsilon_H-\Delta(z)},\qquad
n_H=-g_H(\beta^-).
$$

Bisect the trial occupation $x$ on $[0,1]$ until the occupation at level $\epsilon_d+Ux$ agrees with $x$ to $10^{-11}$. Evaluate the dynamic diagram **once** at this level:

$$
\Sigma(i\omega_j)=U n_H+U^2\int_0^\beta e^{i\omega_j\tau}
g_H(\tau)^2g_H(\beta-\tau)\thinspace d\tau,\qquad
G^{-1}=i\omega_j-\epsilon_d-\Delta-\Sigma .
$$

The plus sign follows from $g_H(-\tau)=-g_H(\beta-\tau)$. Replacing the product by $g_H(\tau)^3$ works only at symmetry. Inverting the Dyson denominator resums insertions of this approximate self-energy; the internal lines remain Hartree lines.

For the inverse Fourier transform, `to_tau` restores $1/z+\epsilon_H/z^2$ analytically. The endpoints are $g_H(0^+)=n_H-1$ and $g_H(\beta^-)=-n_H$. `to_iw` integrates the piecewise-linear product on the time mesh. The physical occupation follows from $-G(\beta^-)$, with the first moment $\epsilon_d+U n_H$.

## Example

From `second_order/sopt_iw/`, after [installing Zeleno](../README.md#run-and-reuse):

```sh
mkdir -p build
c++ -O3 -std=c++20 -I../../include example.cpp -o build/sopt
./build/sopt > build/cpp.dat
python example.py > build/python.dat
python plot.py
```

The [input](input.dat) columns are $D,V,U,\epsilon_d,\beta,N,N_\tau$. The semicircular bath has $D=1$, $V=0.25$ and $\Gamma=2V^2/D=0.125$. We use $U=0.5$, $\beta=64$, $N=256$ positive frequencies and $N_\tau=1024$ time panels. The [C++](example.cpp) and [Python](example.py) calls to `sopt(axis, ed, U)` produce the [full table](../README.md#run-and-reuse), ordered from $j=-N$ to $N-1$. Index $N$ is the first positive frequency.

## Results

At $\omega_0=\pi/64$, the [reference rows](reference.dat) give:

| $\epsilon_d$ | $n_H$ | $n$ | $\mathrm{Re}\thinspace G(i\omega_0)$ | $-\mathrm{Im}\thinspace G(i\omega_0)$ | $-\mathrm{Im}\thinspace\Sigma(i\omega_0)$ |
|---:|---:|---:|---:|---:|---:|
| −0.250 | 0.500000 | 0.500000 | 0 | 4.723759 | 0.043594 |
| −0.125 | 0.359408 | 0.440054 | −0.411728 | 4.924064 | 0.033572 |

For the asymmetric level, $\mathrm{Re}\thinspace g_H(i\omega_0)=-1.75048$. The correction brings the charge closer to half filling, while the static self-energy remains $U n_H=0.179704$. Replacing $n_H$ by the new $n$ here would change the approximation. The [real-axis calculation](../sopt_real/) gives $n=0.440049$.

As an independent check, set $V=0$ and $\epsilon_d=-U/2$. Then $g_H(\tau)=-1/2$ and $\Sigma(z)=U/2+U^2/(4z)$, the exact symmetric atomic self-energy.
