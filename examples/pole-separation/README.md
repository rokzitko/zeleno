# Does a zero of the impurity propagator require a bath level?

Run `python example.py` or compile `example.cpp`. Consider an impurity at zero
energy with a specified dynamical self-energy $\Sigma(z)=s^2/z$ and a bath
level at zero with hopping $V$. Both terms can be represented by coupling to
auxiliary orbitals. This is a prescribed self-energy model.

$$
G(z)=\frac{z}{z^2-s^2-V^2}.
$$

The two lines at $\pm\sqrt{s^2+V^2}$ each carry weight $1/2$. Inverting the
propagator detects a single pole of residue $s^2+V^2$. The columns give its
energy, the inverse residue, the declared self-energy residue and the remaining
bath weight. For $V=0$ the pole cancels completely.
