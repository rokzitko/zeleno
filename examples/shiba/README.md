# Yu–Shiba–Rusinov states of a classical spin

A static magnetic scatterer in a wide, particle-hole symmetric $s$-wave host has opposite exchange potentials in the two spin blocks. Neglect potential scattering and gap suppression. The input specifies $\Delta$, $\alpha=\pi\rho_0 |V|>0$, the observation cutoff and the number of panels. Use energy units with $\pi\rho_0=1$, where $\rho_0$ is the normal density per spin.

For the spin-up block take $V=-\alpha$. The two eigenvalues of the host Nambu propagator in the gap are $g_\pm=-(E\pm\Delta)/\sqrt{\Delta^2-E^2}$. The electron element is the mean of $g_\pm/(1+\alpha g_\pm)$. The zero of $1+\alpha g_+$ and the derivative there give

$$
E_b=\Delta\frac{1-\alpha^2}{1+\alpha^2},\qquad
W_\uparrow=\frac{2\alpha\Delta}{(1+\alpha^2)^2}.
$$

Above the gap use $g_\pm=-i(E\pm\Delta)/\sqrt{E^2-\Delta^2}$. Taking the imaginary part yields the square-root onset used in the program. The continuum is even; the opposite spin has the reflected line. For the introductory map use $g_\pm(z)=-(z\pm\Delta)/\sqrt{\Delta^2-z^2}$ and average the two spins and the two Nambu eigenchannels, giving $\sum_\pm g_\pm(z)/[2(1-\alpha^2g_\pm(z)^2)]$.

Columns are $\alpha$, spin-up energy and weight, number of distinct spin-averaged lines, spin-averaged subgap weight and continuum density at 1.5. The spin-up state moves from $+0.6$ through zero to $-0.6$. At $\alpha=0.5$ each spin-averaged line carries 0.32. At $\alpha=1$ the two contributions coincide: `merge_poles()` gives a single zero-energy line of weight 0.5. At $\alpha=2$ the two line positions are the same as for $\alpha=0.5$, but the spin labels have exchanged and the weights have fallen by a factor of four.

These are local densities in a **finite observation window** of a wide-band model. Imposing unit normalization on this window or using its truncated transform to derive the quoted infinite-band energy would be inconsistent.
