# Yu–Shiba–Rusinov states of a classical spin

A classical magnetic impurity in an $s$-wave superconductor produces exchange potentials of opposite sign in the two spin blocks. We assume a wide, particle-hole symmetric band and neglect potential scattering and the local suppression of the order parameter. The input specifies $\Delta$, $\alpha=\pi\rho_0 |V|>0$, the energy cutoff and the number of integration intervals. The energy unit is chosen such that $\pi\rho_0=1$, where $\rho_0$ is the normal-state DOS per spin.

In the spin-up block $V=-\alpha$. Inside the gap the eigenvalues of the host Nambu Green's function are $g_\pm=-(E\pm\Delta)/\sqrt{\Delta^2-E^2}$. The electron component of the impurity-site Green's function is the average of $g_\pm/(1+\alpha g_\pm)$ over the two eigenchannels. The zero of $1+\alpha g_+$ and the slope at this zero determine the bound-state energy and residue:

$$
E_b=\Delta\frac{1-\alpha^2}{1+\alpha^2},\qquad
W_\uparrow=\frac{2\alpha\Delta}{(1+\alpha^2)^2}.
$$

![Spin-up spectral density and the crossing of the two spin branches. Marker areas are proportional to the pole residues.](../../docs/figures/shiba.png)

The map shows the wide-band spin-up spectrum at $\eta=0.0125\Delta$. The two branches on the right are unbroadened; the marker areas give the relative weights in the respective spin channels.

For $E>\Delta$, analytic continuation gives $g_\pm=-i(E\pm\Delta)/\sqrt{E^2-\Delta^2}$. The resulting continuum has a square-root onset and is even in energy. The spin-down pole is the particle-hole image of the spin-up pole. The spin-averaged spectrum in the introduction follows from $\sum_\pm g_\pm(z)/[2(1-\alpha^2g_\pm(z)^2)]$, with $g_\pm(z)=-(z\pm\Delta)/\sqrt{\Delta^2-z^2}$.

The columns give $\alpha$, the spin-up pole energy and residue, the number of distinct poles after spin averaging, the spin-averaged subgap weight and the continuum density at $E=1.5$. The spin-up state crosses zero as its energy decreases from $+0.6$ to $-0.6$. At $\alpha=0.5$ each spin-averaged pole has residue $0.32$. At $\alpha=1$ the poles coincide and `merge_poles()` gives a single pole of residue $0.5$. The energies at $\alpha=2$ are the same as at $\alpha=0.5$, but the spin assignments are interchanged and the residues are smaller by a factor of four.

Only a finite energy interval of the wide-band spectrum is retained. Its integral need not be unity, and its truncated Hilbert transform cannot be used to derive the infinite-band bound-state energy.
