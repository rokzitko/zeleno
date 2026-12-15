# Second-order solvers for the Anderson impurity

How much does the predicted impurity charge depend on the propagator used inside the second-order diagram? These six calculations solve the same equilibrium, spin-degenerate Anderson impurity with a **fixed hybridization**. Each directory contains C++20 and Python programs, inputs, a reference table, a figure and its plotting script.

| Approximation | Internal propagator | Matsubara | Real frequency |
|---|---|---|---|
| Second-order perturbation theory (SOPT) | Self-consistent Hartree propagator, used once | [sopt_iw](sopt_iw/) | [sopt_real](sopt_real/) |
| Iterated perturbation theory (IPT) | Auxiliary level adjusted to the interacting occupation; rational interpolation | [ipt_iw](ipt_iw/) | [ipt_real](ipt_real/) |
| Self-consistent second Born | Dressed propagator on all three lines | [born_iw](born_iw/) | [born_real](born_real/) |

![Asymmetric impurity: spectra, direct Matsubara results with spectral integrals overlaid and the difference between the two calculations](comparison.png)

For $\epsilon_d=-U/4$, the three spectra have similar peak heights but different weight below the Fermi energy. The middle panel compares direct Matsubara values (lines) with the spectral integral $G_A(i\omega_n)=\int A(E)/(i\omega_n-E)\thinspace dE$ (circles at the first ten frequencies). The right panel shows the absolute difference of the **complex** values.

| Method | $n$ from Matsubara | $n$ from real frequencies | $A(0)$ | $-\mathrm{Im}\thinspace\Sigma^R(0)$ |
|---|---:|---:|---:|---:|
| SOPT | 0.440054 | 0.440049 | 2.34977 | 0.008806 |
| IPT | 0.398493 | 0.398491 | 2.12846 | 0.009467 |
| Second Born | 0.388663 | 0.388661 | 2.15317 | 0.007774 |

Here $n$ is the occupation **per spin**. The spread between approximations is much larger than the difference between axes for any one approximation. At particle–hole symmetry all three give $n=1/2$, and the SOPT and IPT self-energies coincide at every frequency. Second Born still changes the line shape.

## Model and conventions

With energies measured from the chemical potential and $k_B=\hbar=1$,

$$
H=\epsilon_d\sum_\sigma n_\sigma+U n_\uparrow n_\downarrow
+\sum_{k\sigma}\epsilon_k c^\dagger_{k\sigma}c_{k\sigma}
+\sum_{k\sigma}(V_k d^\dagger_\sigma c_{k\sigma}+\mathrm{H.c.}),
\qquad n_\sigma=d^\dagger_\sigma d_\sigma .
$$

We take $U\geq 0$ and $n=\langle n_\uparrow\rangle=\langle n_\downarrow\rangle$. The **full** self-energy includes the Hartree term. The input level $\epsilon_d$ excludes this shift:

$$
\Delta(z)=\sum_k\frac{|V_k|^2}{z-\epsilon_k},\qquad
G(z)=\frac{1}{z-\epsilon_d-\Delta(z)-\Sigma(z)},\qquad
A(\omega)=-\frac{1}{\pi}\mathrm{Im}\thinspace G^R(\omega).
$$

Both rows of each `input.dat` use a normalized semicircular bath of half-bandwidth $D=1$, hybridization $V=0.25$, repulsion $U=0.5$ and inverse temperature $\beta=64$. The rows differ in $\epsilon_d=-0.25$ and $-0.125$. Zeleno's `semicircle` gives

$$
\Delta(z)=V^2\frac{2}{z+\sqrt{z^2-D^2}},\qquad
\Gamma=-\mathrm{Im}\thinspace\Delta^R(0)=2V^2/D=0.125,
$$

with the square root asymptotic to $z$. Thus $U=4\Gamma$ and $T=\Gamma/8$. The band is finite; using a constant $-i\Gamma$ instead changes both the model and its high-frequency expansion.

## One diagram, two evaluations

Write the second-order contribution as $U^2 P_g$, where $g$ denotes one spin component of the chosen internal propagator. For a local interaction between opposite spins there is no extra factor of two. In imaginary time,

$$
P_g(\tau)=-g(\tau)^2g(-\tau)=g(\tau)^2g(\beta-\tau),
\qquad 0<\tau<\beta .
$$

On the real axis let $a(E)=-\mathrm{Im}\thinspace g^R(E)/\pi$, $p=af$, $q=a(1-f)$, $f(E)=1/(e^{\beta E}+1)$ and $\widetilde p(E)=p(-E)$. For the usual convolution on the energy axis,

$$
\rho_P=p\ast p\ast\widetilde q+q\ast q\ast\widetilde p,\qquad
P_g(z)=\int\frac{\rho_P(E)}{z-E}\thinspace dE .
$$

The reflected line carries the opposite energy sign. These expressions are related by inserting the spectral representation of $g(\tau)$ and doing the $\tau$ integral. For normalized $g$ with occupation $n_g$, the integral of $\rho_P$ is $n_g^2(1-n_g)+(1-n_g)^2n_g=n_g(1-n_g)$. This fixes the $1/z$ coefficient of $P$. The programs compute the two representations independently, without analytic continuation.

## Run and reuse

From the repository root, install Zeleno in a Python environment with Python 3.10 or later. Matplotlib is needed only for figures. The C++ programs require a C++20 compiler and the repository headers.

```sh
python -m pip install . matplotlib
python second_order/check.py
python second_order/figures.py
```

The [Python](aim.py) and [C++](aim.hpp) solvers take a sampled hybridization, so the semicircle is only a choice in the examples. For instance, from `second_order/` this computes an IPT solution for a bath with two discrete levels:

```python
import zeleno as z
import aim

delta = z.Spectrum.from_poles([z.Pole(-0.4, 0.03), z.Pole(0.4, 0.03)])
iw = z.matsubara_grid(256, beta=32, full=True)
axis = aim.Matsubara(z.MatsubaraGF(iw.imag, delta(iw), beta=32), panels=1024)
result = aim.ipt(axis, ed=-0.125, U=0.5)
print(result.n, result.sigma.values[256])
# 0.44311227...  (0.10311980...-0.17166957...j)
```

The same calculation in C++ uses `GF::to_iw` to construct the sampled hybridization. Save as `two_levels.cpp` in `second_order/` and compile with `c++ -O3 -std=c++20 -I../include two_levels.cpp -o two_levels`.

```cpp
#include "aim.hpp"
#include <zeleno/gf.hpp>
#include <iostream>

int main() {
  const zeleno::GF delta(zeleno::Spectrum::from_poles({{-.4,.03},{.4,.03}}));
  const aim::Matsubara axis(delta.to_iw(256,32.),1024);
  const auto result = aim::ipt(axis,-.125,.5);
  std::cout << result.n << ' ' << result.sigma.values()[256] << '\n';
}
```

For a continuous bath on a real grid, use `aim.RealAxis(delta_samples, beta)` or `aim::RealAxis(delta_samples,beta)` with a fermionic `RealFrequencyGF`. In either language `sopt(axis, ed, U)`, `ipt(axis, ed, U)` and `born(axis, ed, U)` return:

| Field | Meaning |
|---|---|
| `g`, `sigma` | Zeleno `MatsubaraGF` or `RealFrequencyGF` on the input mesh |
| `n`, `n_ref` | Physical occupation and the occupation used in $\Sigma_\infty=U n_{\rm ref}$ |
| `level` | First spectral moment of the internal propagator: Hartree level, IPT auxiliary level or $\epsilon_d+\Sigma_\infty$ for Born |
| `residuals` | Absolute Hartree or IPT occupation mismatches, or the unmixed Born residual in energy units |

Each program writes two blocks, one per input row. Comment lines report the step count and last residual. Numerical columns are `ed omega ReG ImG ReSigma ImSigma n n_ref level`, where `omega` is real even on the Matsubara axis. `reference.dat` gives selected rows of the full output for regression checks. Its digits identify a particular mesh calculation.

### Resolution and validity

- **Matsubara.** Supply a full fermionic mesh with conjugate symmetry and $\Delta(z)=O(1/z)$. The transform restores the $1/z$ and $1/z^2$ terms of each propagator. The examples use 256 positive and 256 negative frequencies and 1024 uniform time panels. Increase the frequency cutoff and the time resolution when lowering $T$.
- **Real frequency.** Supply boundary values at $\eta=0$ on $2m+1$ uniform points spanning $[-W,W]$, including zero. Here $W=4$ and $m=1024$. Each internal spectrum must be a **resolved continuum**. Isolated lines, including bound states outside a band, require separate treatment. The solver rejects a trapezoidal mass differing from unity by more than $10^{-3}$; smaller missing weights can escape this check. Increase $W$ at fixed spacing to test the cutoff, and increase $m$ at fixed $W$ to resolve narrow features.
- **Accuracy.** SOPT is a single second-order correction about Hartree. IPT interpolates to the atomic limit. Second Born sums a subset of higher orders by dressing the lines. Agreement across axes tests the numerical calculations, not the accuracy of these approximations in the strong-coupling regime.

### Checks and reproduction

`python second_order/check.py` compiles the six C++ programs in a temporary directory, compares every output row against Python, and checks the stored samples. It also checks $U=0$, a one-pole diagram, the symmetric atom, the asymmetric atomic IPT solution against its partition function, an explicit triple sum for the two scattering channels, causality, moments, symmetry and convergence. `--write` regenerates the selected tables after the checks.

`python second_order/check.py --refine` doubles both Matsubara mesh sizes and halves the real-frequency spacing in Python, at fixed $\beta$ and $W$. The maxima over the six method/level combinations are:

| Absolute difference between axes | Supplied meshes | Refined meshes |
|---|---:|---:|
| Occupation per spin | $5.00\times10^{-6}$ | $1.27\times10^{-6}$ |
| $G$, first 16 positive frequencies | $5.10\times10^{-4}$ | $1.28\times10^{-4}$ |
| $\Sigma$, first 16 positive frequencies | $6.02\times10^{-6}$ | $1.50\times10^{-6}$ |

The comparison integrates the piecewise-linear real-axis densities at $i\omega_n$ and restores the self-energy constant separately. The differences include interpolation and cutoff errors as well as errors from the two impurity solves.

## Related work

- B. Horvatić, D. Sokčević and V. Zlatić, [Finite-temperature spectral density for the Anderson model](https://doi.org/10.1103/PhysRevB.36.675).
- H. Kajueter and G. Kotliar, [New Iterative Perturbation Scheme for Lattice Models with Arbitrary Filling](https://doi.org/10.1103/PhysRevLett.77.131), and M. Potthoff, T. Wegner and W. Nolting, [Interpolating self-energy of the infinite-dimensional Hubbard model](https://doi.org/10.1103/PhysRevB.55.16132). The IPT cases here use finite-temperature occupation matching and the atomic pole, rather than a zero-temperature Friedel condition or an additional band-shift moment.
- A.-M. Uimonen et al., [Comparative study of many-body perturbation theory and time-dependent density functional theory in the out-of-equilibrium Anderson model](https://doi.org/10.1103/PhysRevB.84.115103), for the second-Born diagrams in a more general setting.
