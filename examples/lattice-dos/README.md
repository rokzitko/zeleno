# A chain edge, a square-lattice saddle and a Lieb flat band

What does a taller peak mean when the resolution improves? Compare three nearest-neighbor lattices at the same half-bandwidth $D=1$. The density is per site and spin, averaged over the three sites of the Lieb cell. The hopping magnitudes are $1/2$, $1/4$ and $1/(2\sqrt{2})$, respectively. These models follow Struktura's [single-band](https://github.com/rokzitko/struktura/blob/master/examples/gamma/01_single_band_dos.py) and [orbital DOS](https://github.com/rokzitko/struktura/blob/master/examples/gamma/02_orbital_dos.py) examples, rescaled from full bandwidth one.

The input gives $\omega$, Lorentzian half width $\eta>0$ and momentum count $N$. Put $z=\omega+i\eta$. The first two output columns repeat $\omega,\eta$. The next four give $-\mathrm{Im}\thinspace G(z)/\pi$ for the chain, square lattice, dispersive Lieb bands and flat Lieb band. Add the last two columns for the full Lieb DOS.

## Integrate one momentum exactly

For a cosine band of half-width $d$, `chain(z,d)` gives $C(z;d)=1/[\sqrt{z-d}\sqrt{z+d}]$ with principal roots. For the square lattice, integrate over $k_y$ first, then apply the midpoint rule to $k_x$:

$$
S(z;d)=\frac{1}{\pi}\int_0^\pi C(z+(d/2)\cos k;d/2)\thinspace dk .
$$

This leaves only one numerical integral. Double $N$ at fixed $\eta$ before decreasing the width. The independent reference uses $S(z;d)=2K((d/z)^2)/(\pi z)$, where $K$ takes the elliptic parameter.

## Keep the flat band separate

The Lieb energies are zero and $\pm\sqrt{1/2+(\cos k_x+\cos k_y)/4}$. Summing their three resolvents and dividing by three gives

$$
G_{\rm Lieb}(z)=\frac{1}{3z}+\frac{2z}{3}S(z^2-1/2;1/2).
$$

The second argument here is in **squared** energy units. The first argument has negative imaginary part at negative $\omega$; keeping that sign is essential. The two dispersive bands have logarithmic peaks at $\pm1/\sqrt{2}$. The flat band contributes an exact pole at zero with weight $1/3$, even though it touches both dispersive bands.

## Change the resolution

Reducing $\eta$ from $0.04$ to $0.01$ nearly doubles the chain DOS at the edge ($0.804$ to $1.596$). At the square-lattice saddle the increase is additive, from $0.933$ to $1.214$, close to $(2/\pi^2)\log 4$. The Lieb line height quadruples from $2.653$ to $10.610$ because its area stays fixed. All three peaks grow, but only one has a nonzero limiting weight in a shrinking energy interval.
