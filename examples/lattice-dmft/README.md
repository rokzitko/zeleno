# Updating the Weiss field for a two-band lattice

For a general dispersion the hybridization is not proportional to the local Green's function. This example computes both the dispersive and dissipative parts of the bath from a trial self-energy in one scalar DMFT step.

## Energy convention

Each input row is a left edge, right edge and constant DOS per spin in bare lattice energies. The two bands $[-2,-1]$ and $[0,1]$ each carry weight $1/2$. The local level is the mean $\epsilon_d=-1/2$. Set $\mu=0.35$ and $\Sigma(z)=0.1+0.16/z$. The shift $0.1$ is included in the self-energy.

For `H = GF(dos)` the expression `G = H(q)` is a composition with $q=z+\mu-\Sigma$. We can evaluate the integral independently on the upper half-plane:

$$
G(z)=\tfrac12[\log(q+2)-\log(q+1)+\log(q)-\log(q-1)] .
$$

The logarithms are principal values of the complex logarithm at the individual arguments. The gap contributes no spectral integral. The bath and Weiss field follow from

$$
\Delta=q-\epsilon_d-G^{-1},\qquad \mathcal G_0=(G^{-1}+\Sigma)^{-1}.
$$

![Two equal boxes in the bare DOS, and real and imaginary parts of G and Delta on the imaginary axis.](../../docs/figures/lattice-dmft.png)

## Reference values

At $\beta=16$ the first positive frequency is $\pi/16$. The first row contains $\omega_n$, the two components of $G$ ($0.119275,-0.569164$), the two components of $\Delta$ ($0.397296,-0.671826$) and the imaginary part of $\mathcal G_0$ ($-0.905604$). Symbols mark the eight Matsubara points. Curves evaluate the same functions on the positive imaginary axis. `reference.py` calculates the Weiss field as $1/(z+0.85-\Delta)$; both programs also check the hybridization against the centered lattice moments.

The band centers lie one energy unit to either side of the mean and each band has internal variance $1/12$. Thus $z\Delta(z)$ tends to $13/12$. Subtracting the band center twice would leave a spurious static term.
