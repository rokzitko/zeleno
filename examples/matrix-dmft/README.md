# Two-orbital DMFT with noncommuting matrices

Two identical sites are connected by a hopping matrix $T$. In the even and odd sectors their one-body Hamiltonians are $h+T$ and $h-T$. A local trial self-energy acts only in orbital zero. With energies measured from the chemical potential,

$$
h=\begin{pmatrix}
0.25 & 0.1 \\
0.1 & -0.25
\end{pmatrix},\qquad
T=\mathrm{diag}(0.5,-0.25),\qquad
\Sigma(z)=\mathrm{diag}(0.25,0)/z.
$$

The programs set $Q=zI-h-\Sigma$ and **invert before averaging**:

$$
G=\tfrac12[(Q-T)^{-1}+(Q+T)^{-1}],\qquad
\mathcal G_0=(G^{-1}+\Sigma)^{-1},\qquad
\Delta=zI-h-\mathcal G_0^{-1}.
$$

The alternative real-space calculation eliminates the second site, giving $\Delta=TQ^{-1}T$. Moving $T$ through the inverse would change the off-diagonal entries. The coefficient of $1/z$ in $\Delta$ is $T^2=\mathrm{diag}(1/4,1/16)$; `high_frequency(1)` checks this sum rule. `G.decompose()` also gives the local spectral lines from both momentum sectors.

![Local and Weiss propagators and the complex off-diagonal bath element on the imaginary axis.](../../docs/figures/matrix-dmft.png)

## Independent six-level reference

On each site add an auxiliary orbital at zero energy coupled to orbital zero by $1/2$. Eliminating it gives exactly the prescribed self-energy. `reference.py` inverts this six-level Hamiltonian directly. Deleting only the first site's auxiliary orbital gives the Weiss field. The curves show the Schur-complement solution and the symbols the independent finite-system values.

The input column is positive $\omega$ in $z=i\omega$. The output gives $\omega$, $\mathrm{Im}\thinspace G_{00}$, $\mathrm{Re}\thinspace\Delta_{01}$, $\mathrm{Im}\thinspace\Delta_{01}$ and the imaginary part of the Weiss field in orbital zero. At $\omega=0.125$ these four observables are $-0.431585$, $0.011601$, $0.017155$ and $-1.895273$.
