# Adaptive broadening of a narrow line and an elastic pole

Run `python example.py`. Each row describes one twist, with one inelastic line and a pole at zero.
Here $\Lambda=2$, $T=0.1$, $\alpha=1$ and $N_z=2$. The logarithmic widths are $0.02$ and $0.12$.
The first pass gives integrated weights $0.4$ and $0.35$ in the two lines and returns
$W_0=0.25$ separately. In particular, zero regular density at $\omega=0$ does not mean zero elastic weight.

The final pass convolves the full measure with the negative Fermi derivative at $\sigma=0.3T$.
The elastic pole alone contributes $W_0/(4\sigma)=2.08333\ldots$ at the origin.
The narrow line is resolved on an internal mesh. Try `refinement=2` to check the discretization error.

The reference columns are from NRG Ljubljana `broaden` 2026.12, using these two runs,
the five output frequencies and either no final pass or `-x 0.3`. No solver installation is needed.
