# Negative transient weight in a two-site system

Run `python example.py` or [compile the C++ version](../README.md).
Prepare one spinless fermion on site 1. At time zero switch to
$H_f=c_1^\dagger c_2+c_2^\dagger c_1+4n_1n_2$ in hopping units.
With $t$ the earlier time and $s$ the relative time, the retarded function on site 1 is

$$
G^R(t+s,t)=-i\theta(s)
\left[\cos t\cos(t+s)+e^{-4is}\sin t\sin(t+s)\right].
$$

Expanding the trigonometric functions gives the eight terms in `input.dat`, each of the form
$W e^{-i\Omega t}/(z-x)$ after the relative-time transform. At $t=\pi/4$ the four distinct poles
have complex residues. The equal-time anticommutator is one, but $A(0,t)=-8/(15\pi)$.
Keeping only the delta peaks would give zero. Positivity of an equilibrium diagonal spectrum does not apply here.
