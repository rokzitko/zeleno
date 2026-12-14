# Half-filled Hubbard atom

At half filling a symmetric Matsubara sum for the Hubbard atom vanishes at $\tau=0$ for every frequency cutoff, whereas $G(0^+)=-1/2$. The distinction follows from the discontinuity of the time-ordered Green's function and can be studied independently of any error in the excitation spectrum.

## Two transitions for one spin

The input specifies $U=2$, $\beta=8$ and $N=64$ positive fermionic frequencies. The Hamiltonian includes the chemical potential for half filling:

$$
H=U(n_\uparrow-1/2)(n_\downarrow-1/2).
$$

The opposite spin is conserved. Its occupation is zero or one with equal probabilities by particle-hole symmetry. Adding the measured spin costs $-U/2$ or $+U/2$, respectively. With $a=U/2$,

$$
G(z)=\frac{1/2}{z+a}+\frac{1/2}{z-a}=\frac{z}{z^2-a^2},
\qquad G(\tau)=-\frac{\cosh[a(\tau-\beta/2)]}{2\cosh(\beta a/2)} .
$$

![Oscillations of the truncated Matsubara sum near the endpoints. Subtraction of the leading moment restores the one-sided limit.](../../docs/figures/hubbard-atom.png)

## Mott pole of the self-energy

The bare inverse in the centered convention is $z$. Therefore `Sigma = z - G.inverse()` has a single pole, $\Sigma(z)=U^2/(4z)$. The zero of $G$ between the charge excitations produces a **negative** residue in the inverse and a **positive** residue in the self-energy. Both programs extract the pole with `decompose()` and check its energy and residue before sampling. The residue is one in squared energy units for this input. The bath is empty: assigning this pole to a hybridization would change the physical model.

## Expected results

The program generates only the positive frequencies. For this diagonal propagator the negative partners are their complex conjugates in reverse order. `matsubara_values` checks the real frequency column and reconstructs the full input to `iw_to_tau`, ordered by $n=-N,\ldots,N-1$. The first positive frequency, $\omega_0=\pi/\beta$, is at array index $N$. The output is one row:

| Column | Analytic value | Result |
|---|---|---:|
| Imaginary part at $i\omega_0$ | $-\omega_0/(\omega_0^2+a^2)$ | -0.3402311605 |
| $G(\beta/2)$ | $-1/[2\cosh(\beta a/2)]$ | -0.0183094967 |
| $G(0^+)$ | $n_\uparrow-1$ | -0.5 |

## Midpoint and equal-time discontinuity

The midpoint value becomes exponentially small when the charge gap exceeds the thermal scale $T=1/\beta$. The discontinuity is fixed by the anticommutator, independently of $U$. With `m0=0` the positive and negative frequencies cancel pairwise at $\tau=0$ for any $N$. The analytic contribution of the $1/z$ tail selects the limit at $0^+$, which cannot be recovered by increasing $N$ alone.
