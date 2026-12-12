# Negative transient weight in a two-site system

A negative diagonal equilibrium spectrum would signal a problem. After a sudden change of Hamiltonian, coherences in the initial state change the argument for positivity. A two-site model is small enough to identify the terms responsible without time discretization or broadening.

## Fix the earlier of the two times

Run `python example.py` or compile `example.cpp`.
Prepare one spinless fermion on site 1. At time zero switch to
$H_f=c_1^\dagger c_2+c_2^\dagger c_1+4n_1n_2$ in hopping units.
With $t$ the earlier time and $s$ the relative time, the retarded function on site 1 is

$$
G^R(t+s,t)=-i\theta(s)
\left[\cos t\cos(t+s)+e^{-4is}\sin t\sin(t+s)\right].
$$

In the one-particle sector the initial state evolves to $\cos t\thinspace|1\rangle-i\sin t\thinspace|2\rangle$. Removing a particle leaves the vacuum; adding one accesses the doubly occupied state of energy 4. These intermediate states give the first and second terms respectively. Expanding the trigonometric functions gives the eight terms in `input.dat`, each of the form
$W e^{-i\Omega t}/(z-x)$ after the relative-time transform. At $t=\pi/4$ the four distinct poles
have complex residues.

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
