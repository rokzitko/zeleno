# Local diagrams from spectra

The inputs are spectral measures for the individual lines of a diagram. A line at $E$ has **integrated** weight $w$; its contribution to a double integral with another line is proportional to $w_1w_2$, with no frequency spacing or broadening. The functions take a temperature $T\ge0$, with energies measured from the chemical potential and $k_{\rm B}=1$. They use $f_E=f(E,T)$, $\bar f_E=1-f_E$ and $f(0,0)=1/2$. Supply the propagators appropriate to the perturbation theory, including the desired level shifts.

The scalar routines are in `<zeleno/diagrams.hpp>`. The corresponding orbital contractions use `<zeleno/matrix_diagrams.hpp>` and Eigen. The running examples are [one level and an oscillator](../examples/local-diagrams/) and [interference at a complex vertex](../examples/matrix-vertex/).

## Particle-hole and particle-particle channels

Let $dA(E),dB(F)$ be fermionic measures, per spin when spin is not included in an orbital index. Both functions return a `LehmannResult` with a bosonic commutator `spectrum` and a separate `static_weight`. Integrate the row below against $dA(E)dB(F)$. The dynamic contribution is a delta function at the indicated transfer, multiplied by the stated factor.

| Call | Transfer $\Omega$ | Dynamic factor | Static factor at $\Omega=0$ |
|---|---|---|---|
| `particle_hole(a,b,T)` | $F-E$ | $f_E-f_F$ | $f_E\bar f_F$ |
| `particle_pair(a,b,T)` | $E+F$ | $1-f_E-f_F$ | $\bar f_E\bar f_F$ |

For a retarded particle-hole propagator, the result is

$$
C^R_{\rm ph}(\omega)=\int\frac{(f_E-f_F)\thinspace dA(E)dB(F)}
{\omega+i0^+-(F-E)}.
$$

A transition from an occupied state to an empty state therefore has positive residue. In the pair channel the two lines are ordered; for instance they can be spin up and spin down. There is no implicit spin sum, degeneracy factor, exchange subtraction or factor of $1/2$.

### The static term and the sign of the bubble

Two degenerate lines can contribute a finite correlation even though their commutator weight is zero. Only pairs of atoms with **exactly zero transfer** contribute to the static term $S$. A continuous density at zero transfer is part of the dynamic spectrum. Numerical splittings in an input multiplet should be resolved according to the physics before computing the diagram.

At finite temperature the bosonic time-ordered function with the minus sign in its definition is

$$
C(i\nu_m)=\int\frac{d\rho(\Omega)}{i\nu_m-\Omega}
-\beta S\delta_{m0},\qquad \beta=1/T .
$$

Use `result.spectrum.boson_time(tau,beta,result.static_weight)` for the time-domain quantity. The existing `bubble` includes a fermion-loop minus sign: its convention is $-C_{\rm ph}(i\nu_m)$. In particular two identical unit lines at $E$ give a zero commutator but `bubble` at zero transfer is $\beta f_E(1-f_E)$.

```python
import zeleno as z

a = z.Spectrum.from_poles([z.Pole(.2,1)])
t = .2
c = z.particle_hole(a,a,t)
assert not c.spectrum.poles
print(c.static_weight.real)                  # 0.1966119332
print(z.bubble(z.GF(a),z.GF(a),1/t).real)   # 0.9830596662
```

In the particle-hole channel the forward and reverse factors are $f_E\bar f_F$ and $\bar f_E f_F$. For pairing they are $\bar f_E\bar f_F$ and $f_E f_F$. At $\Omega>0$ the reverse term is the forward term times $e^{-\Omega/T}$. Zeleno multiplies the forward correlation by `-expm1(-Omega/T)` and uses the reverse correlation with opposite sign for negative transfer. This preserves a small difference even if the two individual Fermi functions round to the same number. At $T=0$ it splits the occupied and empty measures directly.

## Dynamic second-order self-energy

`second_order(a,b,c,interaction,T)` returns a `Spectrum`. With $U$ the real interaction and $H$ the energy of the reversed line, the weight at $E+F-H$ is

$$
U^2\left[\bar f_E\bar f_F f_H+f_E f_F\bar f_H\right]\thinspace dA(E)dB(F)dC(H).
$$

For a spin-diagonal local Hubbard interaction and external spin $\sigma$, take $A=G_\sigma$ and $B=C=G_{-\sigma}$ in spectral notation. This is the order-$U^2$ dynamic diagram. A bare calculation uses bare lines; a skeleton calculation uses dressed lines. The function neither iterates Dyson's equation nor adds the static Hartree contribution $U n_{-\sigma}$.

For normalized inputs and $B=C$, integrating the two terms gives an independent high-frequency check:

$$
\int d\rho_{\Sigma^{(2)}}=U^2 n_{-\sigma}(1-n_{-\sigma}).
$$

At half filling the result is $U^2/4$, even if the input has both lines and bands. In the following example a line of weight $1/2$ at zero also generates an isolated contribution $U^2(1/2)^3/4=1/8$ at $U=2$.

```python
import zeleno as z

a = z.Spectrum([-1,1],[.25,.25],[z.Pole(0,.5)])
s = z.second_order(a,a,a,2.,0.,rtol=2e-4)
print(s.moment(0),s.pole_weight(-.1,.1))     # approximately 1, exactly 1/8
```

## Fermion and boson

`fermion_boson(a,b,T,static_weight=0)` takes a fermion spectrum and a **commutator** spectrum for the boson. The dynamic factor at $E+\Omega$ is

$$
[1+n_B(\Omega)-f_E]\thinspace dA(E)dB(\Omega),\qquad
n_B(\Omega)=\frac{1}{e^{\Omega/T}-1}.
$$

Supply any scalar coupling squared as a multiplier of the result, or include it once in the boson measure and its static weight. A static bosonic correlation $S$ adds $S\thinspace dA(E)$ at the original fermion energies. A nonzero commutator pole at zero is rejected. For example, an oscillator displacement has a negative residue at $-\Omega_0$ and a positive one at $+\Omega_0$. Supplying two positive residues would give the wrong sign for the lower sideband.

The kernel splits into $\bar f_E(1+n_B)+f_E n_B$. For $T>0$ and a band touching zero, factor out the energy before interpolation: $\Omega n_B$ and $\Omega(1+n_B)$ both tend to $T$. Supply a zero prefactor knot at zero or a positive power at the zero-energy edge of each such band. A one-sided density proportional to $|\Omega|^p$ becomes proportional to $|\Omega|^{p-1}$, integrable for $p>0$. At zero temperature the positive and negative frequency parts enter separately.

## Orbital vertices

For matrix measures, a vertex $V$ has one row per output channel and one column per ordered tuple of incoming orbitals. Use zero-based indices, **last index fastest**: $(i,j)\mapsto i d_B+j$ or $(i,j,k)\mapsto(i d_B+j)d_C+k$. With $X$ from the following table the orbital weight is $V X V^\dagger$, multiplied by the thermal factor above. Transposition refers to orbital indices, not to the frequency argument.

| Call | Matrix $X$ under the integral |
|---|---|
| `matrix_particle_hole(a,b,V,T)` | $dA^T\otimes dB$ |
| `matrix_particle_pair(a,b,V,T)` | $dA\otimes dB$ |
| `matrix_second_order(a,b,c,V,T)` | $dA\otimes dB\otimes dC^T$ |
| `matrix_fermion_boson(a,b,V,T)` | $dA\otimes dB$ |

The first two calls return `MatrixLehmannResult`, including the contracted static matrix. The other two return `MatrixSpectrum`. For the mixed diagram the optional `static_weight` is a $d_B\times d_B$ matrix in the **input boson** basis. In the last two calls include coupling amplitudes in $V$; the right vertex supplies their complex conjugates. For antisymmetrized interactions, specify the exchange amplitudes and the normalization appropriate to the ordered tuples.

For example, with $V=(1,0,iq,0)$, real $q$ and rank-one transition spinors $a=(1,i)^T$ and $b=(1,1)^T$, the particle-hole residue is $|V(a^\ast\otimes b)|^2=(1+q)^2$ for a fully allowed transition. The transpose on the first measure is essential. The similarly named `MatrixSpectrum.particle_hole()` instead performs a Nambu transformation of one measure.

## Accuracy and cost

Each convolution handles pairs of poles by exact energy shifts and products of residues, and pole–band pairs by translation. The continuum is interpolated after thermal splitting and continuum convolution. `atol`, `rtol` and `max_points` control each intermediate table, not a bound on the final observable. Repeated convolutions can amplify small errors; compare masses, transfer thresholds and values at the frequencies of interest as the tolerances are tightened. A marginal inverse-logarithmic edge cannot enter a continuum–continuum convolution.

The matrix implementation sums scalar diagrams for pairs of nonzero vertex columns. For $K$ active columns this can require $K^2$ scalar calculations, and independent band thresholds are kept separate. Dense three-line vertices are intended for small orbital spaces. Project onto the relevant symmetry sector before contraction when possible.
