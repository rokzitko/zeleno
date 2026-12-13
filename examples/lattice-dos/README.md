# Band-edge, saddle-point and flat-band singularities

The dependence of the peak height on the energy resolution distinguishes three types of singularities in the DOS. We compare the nearest-neighbor chain, square and Lieb lattices at fixed half-bandwidth $D=1$. The hopping amplitudes have magnitudes $1/2$, $1/4$ and $1/(2\sqrt{2})$, respectively. The DOS is normalized per site and spin, with an average over the three sites of the Lieb unit cell. The dispersions correspond to Struktura's [single-band](https://github.com/rokzitko/struktura/blob/master/examples/gamma/01_single_band_dos.py) and [orbital DOS](https://github.com/rokzitko/struktura/blob/master/examples/gamma/02_orbital_dos.py) examples, rescaled from unit full bandwidth.

The input specifies $\omega$, the Lorentzian half-width $\eta>0$ and the number $N$ of momentum points. The output gives $\omega,\eta$ followed by $-\mathrm{Im}\thinspace G(\omega+i\eta)/\pi$ for the chain, the square lattice, and the dispersive and flat bands of the Lieb lattice separately. The sum of the last two columns is the full Lieb DOS.

![Dispersion and DOS of the chain, square and Lieb lattices at two resolutions. The arrow gives the integrated flat-band weight.](../../docs/figures/lattice-dos.png)

## Reduction of the Brillouin-zone integral

For a cosine band of half-width $d$, `chain(z,d)` evaluates $C(z;d)=1/[\sqrt{z-d}\sqrt{z+d}]$ with principal square roots. For the square lattice the integral over $k_y$ has this form at fixed $k_x$. The remaining integral over $k_x$ is evaluated by midpoint quadrature. With $z=\omega+i\eta$,

$$
S(z;d)=\frac{1}{\pi}\int_0^\pi C(z+(d/2)\cos k;d/2)\thinspace dk .
$$

Convergence of the remaining one-dimensional integral can be tested by doubling $N$ at fixed $\eta$. The independent reference uses $S(z;d)=2K((d/z)^2)/(\pi z)$, where the argument of $K$ is the elliptic parameter.

## Flat-band contribution

The Lieb energies are zero and $\pm\sqrt{1/2+(\cos k_x+\cos k_y)/4}$. Summing their three resolvents and dividing by three gives

$$
G_{\rm Lieb}(z)=\frac{1}{3z}+\frac{2z}{3}S(z^2-1/2;1/2).
$$

Both arguments of $S$ in this expression have dimensions of energy squared. For $\omega<0$ the first argument lies in the lower half-plane, which fixes the branch of the resolvent. The logarithmic singularities at $\pm1/\sqrt{2}$ arise from the two dispersive bands. The flat band contributes a pole of residue $1/3$ at their common touching point.

## Dependence on the Lorentzian half-width

Reducing $\eta$ from $0.04$ to $0.01$ nearly doubles the chain DOS at the band edge (from $0.804$ to $1.596$). At the square-lattice saddle point the DOS increases from $0.933$ to $1.214$, a difference close to $(2/\pi^2)\log 4$. The flat-band contribution at zero energy increases by a factor of four, from $2.653$ to $10.610$. Only the flat band retains finite weight in a vanishingly small energy interval in the unbroadened spectrum.
