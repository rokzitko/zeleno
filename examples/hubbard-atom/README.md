# Half-filled Hubbard atom

Why does a finite inverse Matsubara transform of a half-filled orbital give zero at the origin when the correct one-sided value is $-1/2$? An isolated interacting site lets us check the spectrum, thermal kernel and discontinuity independently.

## Two transitions for one spin

Run `python example.py` or compile `example.cpp`. The row in `input.dat` specifies $U=2$, $\beta=8$ and $N=64$ **positive** fermionic frequencies. The Hamiltonian already includes the half-filling chemical potential:

$$
H=U(n_\uparrow-1/2)(n_\downarrow-1/2).
$$

The opposite spin is conserved. Its occupation is zero or one with equal probabilities by particle-hole symmetry. Adding the measured spin costs $-U/2$ or $+U/2$, respectively. With $a=U/2$,

$$
G(z)=\frac{1/2}{z+a}+\frac{1/2}{z-a}=\frac{z}{z^2-a^2},
\qquad G(\tau)=-\frac{\cosh[a(\tau-\beta/2)]}{2\cosh(\beta a/2)} .
$$

## Expected results

The program generates only the positive frequencies. For this diagonal propagator the negative partners are their complex conjugates in reverse order. `matsubara_values` checks the real frequency column and reconstructs the full input to `iw_to_tau`, ordered by $n=-N,\ldots,N-1$. The first positive frequency, $\omega_0=\pi/\beta$, is at array index $N$. The output is one row:

| Column | Analytic value | Result |
|---|---|---:|
| Imaginary part at $i\omega_0$ | $-\omega_0/(\omega_0^2+a^2)$ | -0.3402311605 |
| $G(\beta/2)$ | $-1/[2\cosh(\beta a/2)]$ | -0.0183094967 |
| $G(0^+)$ | $n_\uparrow-1$ | -0.5 |

## A small midpoint and a fixed jump

The midpoint suppresses excitations far above $T=1/\beta$; it becomes exponentially small as the charge gap grows. The discontinuity instead follows from the anticommutator, independently of $U$. Set `m0=0` in the inverse transform. Positive and negative frequencies cancel in pairs at $\tau=0$ for **any** $N$. Restoring the analytic $1/z$ tail selects the right limit. Increasing $N$ alone cannot select a side of the jump.
