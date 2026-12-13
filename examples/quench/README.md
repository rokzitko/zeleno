# Negative transient weight in a two-site system

The positivity of a diagonal equilibrium spectral function need not extend to a transient spectrum. After a sudden change of the Hamiltonian, coherences in the initial state give rise to complex residues. For a two-site system their contributions can be evaluated without time discretization or broadening.

## Fourier transformation at fixed earlier time

A single spinless fermion is initially localized on site 1. At time zero the Hamiltonian changes to $H_f=c_1^\dagger c_2+c_2^\dagger c_1+4n_1n_2$ in hopping units. With $t$ the earlier time and $s$ the relative time, the retarded Green's function on site 1 is

$$
G^R(t+s,t)=-i\theta(s)
\left[\cos t\cos(t+s)+e^{-4is}\sin t\sin(t+s)\right].
$$

In the one-particle sector the initial state evolves to $\cos t\thinspace|1\rangle-i\sin t\thinspace|2\rangle$. Removing a particle leaves the vacuum; adding one accesses the doubly occupied state of energy 4. These intermediate states give the first and second terms respectively. Expanding the trigonometric functions gives the eight terms in `input.dat`, each of the form
$W e^{-i\Omega t}/(z-x)$ after the relative-time transform. At $t=\pi/4$ the four distinct poles
have complex residues.

![Negative transient spectral density between the poles. The dot marks the unbroadened result at zero frequency and earlier time equal to a quarter period.](../../docs/figures/quench.png)

The map shows $-\mathrm{Im}\thinspace G^R(\omega+0.1i,t)/\pi$ over one period. The red regions have negative spectral density. At $\omega=0$ the unbroadened result is finite for all $t$, so the effect of the display width can be evaluated directly.

## Expected results

At $x=(-1,1,3,5)$ the residues are $(1+i,1-i,1-i,1+i)/4$. Their sum is one and $G^R(t^+,t)=-i$. Away from these poles only the imaginary parts of the residues contribute to the spectrum:

$$
A(0,t)=-\frac1\pi\mathrm{Im}\sum_x\frac{R_x(t)}{-x}
=\frac1{4\pi}\left(-1-1-\frac13+\frac15\right)=-\frac8{15\pi}.
$$

The numerical row is `1  -0.169765272631355`. Keeping only the delta peaks would give zero. `diagnose_quench` passes the anticommutator test and marks equilibrium positivity inapplicable.

## Dephasing

`time_average()` removes terms oscillating at $\Omega=\pm2$. The four remaining real residues are all $1/4$, so the time-averaged density at zero is zero. This change reflects loss of phase information, not a change of normalization. The earlier-time transform used here and the center-time transform in the Wigner example probe different paths through the same two-time function.

The Python check also writes the same transitions in six-column TDNRG text format and reads them with `read_tdnrg`. For these real $W$, write $x,|\Omega|,W,0,W\thinspace\mathrm{sgn}(\Omega),0$. This preserves the sign of the sine quadrature in $W e^{-i\Omega t}$ even though the frequency column is nonnegative.
