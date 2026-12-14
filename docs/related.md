# Scientific motivation and related software

## Spectral measures as numerical objects

How much spectral weight $W$ remains as the half-width $h$ of a window around a peak shrinks to zero? A bound state retains its full residue. For an integrable singularity in a continuum, $W$ tends to zero even as the mean density of states $W/(2h)$ diverges. Artificial broadening can obscure this distinction and introduce spurious weight in a gap.

![Body-centered cubic lattice with half-bandwidth D. Narrowing the window around the band center raises the mean density of states but reduces the integrated weight.](figures/bcc-peak.png)

| Physical origin | Spectral feature |
|---|---|
| [Bound state in a semiconductor](../examples/hard-gap/) | Isolated delta function in a gap |
| [Flat band on the Lieb lattice](../examples/lieb-flat/) | Delta function where two dispersive bands meet |
| [Extended states in a band](../examples/mixed-spectrum/) | Continuous spectral weight |
| [One-dimensional quadratic band edge](../examples/lattice-dos/) | Inverse-square-root divergence |
| [Two-dimensional saddle point](../examples/square-saddle/) | Logarithmic divergence |
| [Body-centered cubic lattice](../examples/bcc-peak/) | Squared logarithmic divergence |
| Two-dimensional Dirac cone | Linear [pseudogap](../examples/gap-test/) |
| [BCS superconducting gap edge](../examples/bcs-chain/) | Inverse-square-root coherence peak |

`Spectrum` and `MatrixSpectrum` represent the spectral measure as

$$
dA(E)=\sum_j W_j\delta(E-\epsilon_j)\thinspace dE
+\sum_k \chi_{I_k}(E) F_k(E) S_k(E)\thinspace dE .
$$

Each pole has an energy $\epsilon_j$ and an integrated weight $W_j$. The indicator $\chi_{I_k}$ restricts band $k$ to its own interval $I_k$. The intervals can overlap or leave gaps. Only the regular prefactor $F_k$ is interpolated. The scalar factor $S_k$ contains the known powers and logarithms at the band edges. For example, on $[0,D]$ it can be $E^r\log(D/E)$ with $r>-1$. For several orbitals, both $W_j$ and $F_k$ are matrices.

The corresponding `GF` or `MatrixGF` has the form

$$
G(z)=az+b+\int\frac{dA(E)}{z-E}.
$$

For a canonical fermion propagator $a=b=0$. A static self-energy contributes to $b$, and the inverse of a normalized propagator has $a=1$ or the identity matrix. [Green's function algebra and DMFT](gf.md) explains how to evaluate an inverse directly and when its poles and continuum can be recovered.

To our knowledge, Zeleno is the first general-purpose many-body library to combine explicit poles, disjoint bands and factored power-law and logarithmic singularities in one spectral measure for both scalar and matrix Dyson equations.

## Pole approximations and explicit continua

A pole in the Lehmann representation of a finite system can describe an exact transition. The same mathematical form can also approximate a continuous band. For example, a quadrature rule replaces the band integral by a sum over real energies:

$$
G(z)=\int_{E_{\rm min}}^{E_{\rm max}}\frac{\rho(E)}{z-E}\thinspace dE
\quad\longrightarrow\quad
G_N(z)=\sum_{j=1}^N\frac{w_j}{z-E_j}.
$$

Pole sums are convenient for repeated evaluations on the Matsubara axis and for representing a finite bath in exact diagonalization. At fixed $N$ the quadrature puts all the spectral weight on the nodes $E_j$, replacing a branch cut by isolated poles. A fit with poles off the real axis can give a smooth spectral density. In either case, a pole of the approximation need not correspond to a physical bound state.

Consider the [rectangular density of states](../examples/band-shapes/) $\rho(E)=1/2$ on $[-1,1]$. In Zeleno, `Spectrum([-1, 1], [.5, .5])` specifies the density at the two **endpoints** and represents the whole band exactly. Two-point Gauss–Legendre quadrature instead places weight $1/2$ at each of the **nodes** $\pm 1/\sqrt{3}$. In the upper half-plane,

$$
G(z)=\frac12\log\frac{z+1}{z-1},\qquad
G_2(z)=\frac{z}{z^2-1/3}.
$$

Both have the same first four moments $(M_0,M_1,M_2,M_3)=(1,0,1/3,0)$. Yet at the band center $G^R(0)=-i\pi/2$ while $G_2(0)=0$. For a noninteracting DMFT update at half filling, $\Delta(z)=z-1/G(z)$, so

$$
\Delta^R(0)=-\frac{2i}{\pi},\qquad
\Delta_2(z)=\frac{1}{3z}.
$$

The zero-energy bath pole here comes from discretizing a metal. **Track its residue as well as its energy.** For every even $N$, symmetry gives $G_N(0)=0$, but the residue $-1/G_N'(0)$ of the pole in $\Delta_N$ falls from $0.3333$ to $0.1636$ to $0.0808$ for $N=2,4,8$. In the [two-band insulator](../examples/gapped-bands/), by contrast, the zero lies in a genuine gap and the bath pole retains finite weight.

For a pole approximation, check convergence at fixed $z=\omega+i\eta$ before reducing $\eta$. With an explicit continuum, one can take the retarded boundary value directly inside a regular band and test convergence by refining the interpolation of the prefactor.

## Related software

### Meshes and lattice Green's functions

**[TRIQS](https://triqs.github.io/triqs/latest/)** represents Green's functions on meshes and provides tools for interacting quantum systems, including impurity solvers and DMFT applications. A solver can use the Matsubara values of a Zeleno propagator. Keeping the original spectral measure also gives access to the individual residues and band weights. The [TRIQS archive example](../examples/triqs/) illustrates the exchange of sampled data.

**[GfTool](https://gftools.readthedocs.io/en/stable/)** provides analytical Green's functions for several lattices. Its [Lieb-lattice Green's function](https://gftools.readthedocs.io/en/stable/generated/gftool.lattice.lieb.gf_z.html) includes the flat-band pole. Its [density of states](https://gftools.readthedocs.io/en/stable/generated/gftool.lattice.lieb.dos.html) returns the dispersive part, which integrates to $2/3$; the user adds the delta peak separately in spectral integrals.

In the [Zeleno calculation](../examples/lieb-flat/), `Pole(0, 1/3)` and the two logarithmic van Hove singularities belong to the same `Spectrum`. The pole contributes $1/3$ to the zeroth moment, $1/(3z)$ to the Green's function and exactly $1/6$ to $-G(\beta/2)$ at half filling. Removing the pole with `without_poles()` isolates the dispersive contribution to all three quantities.

### Pole expansions and compact representations

**[sop_lake](https://github.com/AlessandroCarbone/sop_lake)** fits the hybridization to a finite sum of poles with matrix residues and solves the resulting impurity problem by exact diagonalization. Its algorithmic inversion routines can recover the self-energy and the updated bath as pole expansions. Zeleno's [lattice update](../examples/lattice-dmft/) evaluates the band integral directly, so any discretization for the impurity solver can be deferred until after the update.

**[dyson](https://github.com/BoothGroup/dyson)** represents Green's functions and self-energies by excitation energies and couplings. Its block Lanczos solvers construct pole expansions that conserve a chosen set of spectral moments. Increasing the number of moments systematically refines the approximation.

**[MiniPole](https://github.com/Green-Phys/MiniPole)** fits compact pole expansions to Matsubara or real-frequency data. For a matrix Green's function the entries share pole locations and the residues are matrices. This is useful for analytic continuation when the input consists of samples rather than a known spectral measure.

**[cppdlr](https://github.com/flatironinstitute/cppdlr)** uses the discrete Lehmann representation to compress imaginary-time Green's functions and solve scalar and matrix Dyson equations. It selects basis energies to approximate the imaginary-time kernel to a prescribed accuracy. The same basis can serve propagators with different physical poles.

### Spectral measures and function approximation

**[Piecewise.jl](https://christopheberthod.github.io/Piecewise.jl/dev/)** fits functions on intervals using combinations of elementary formulas, including logarithms and power laws. **[PiecewiseHilbert.jl](https://christopheberthod.github.io/Piecewise.jl/dev/hilbert.html)** supplies analytic primitives for their Hilbert transforms and uses moments at large frequencies. Berthod's square-lattice example subtracts the logarithmic singularity before fitting the remainder. Zeleno's [square-lattice bath](../examples/square-bath/) illustrates how to retain an energy-dependent prefactor multiplying the logarithm.

**[SpectralMeasures.jl](https://github.com/JuliaApproximation/SpectralMeasures.jl)** computes spectral measures and resolvents of structured self-adjoint operators. For a Jacobi operator, discrete eigenvalues can give delta functions alongside a continuous band. In Zeleno the user can supply these weights and bands directly, without specifying the operator that generated them.

**[ApproxFun.jl](https://juliaapproximation.github.io/ApproxFun.jl/stable/)** provides a general framework for approximating functions and working with operators. Its [weighted spaces](https://juliaapproximation.github.io/ApproxFun.jl/stable/library/) include `JacobiWeight` and `LogWeight`. Zeleno uses the same idea of separating a known singular factor from a regular function, with the latter tabulated on the energy mesh of each band.

**[Chebfun](https://www.chebfun.org/)** represents [Dirac deltas alongside ordinary functions](https://www.chebfun.org/examples/calc/DeltaDerivs.html) and supports [algebraic endpoint singularities](https://www.chebfun.org/docs/guide/guide09.html#93-singularities-other-than-poles). Integrating a delta gives a jump in the cumulative integral, just as a pole contributes its residue to the cumulative weight of a [mixed spectrum](../examples/mixed-spectrum/).

## References

- O. Parcollet *et al.*, [TRIQS: A toolbox for research on interacting quantum systems](https://doi.org/10.1016/j.cpc.2015.04.023), *Comput. Phys. Commun.* **196**, 398–415 (2015).
- A. Weh and A. Östlin, [GfTool](https://doi.org/10.5281/zenodo.4744545), Zenodo.
- T. Chiarotti, N. Marzari and A. Ferretti, [Unified Green's function approach for spectral and thermodynamic properties from algorithmic inversion of dynamical potentials](https://doi.org/10.1103/PhysRevResearch.4.013242), *Phys. Rev. Research* **4**, 013242 (2022).
- A. Carbone, M. Capone, N. Marzari and T. Chiarotti, [Sum-over-poles framework for quantum embedding to approach the real-frequency axis](https://arxiv.org/abs/2610.28472), arXiv:2610.28472 (2026).
- O. J. Backhouse and G. H. Booth, [Constructing “Full-Frequency” Spectra via Moment Constraints for Coupled Cluster Green's Functions](https://doi.org/10.1021/acs.jctc.2c00670), *J. Chem. Theory Comput.* **18**, 6622–6636 (2022).
- L. Zhang, Y. Yu and E. Gull, [Minimal pole representation and analytic continuation of matrix-valued correlation functions](https://doi.org/10.1103/PhysRevB.110.235131), *Phys. Rev. B* **110**, 235131 (2024).
- J. Kaye, H. U. R. Strand and N. Wentzell, [cppdlr: Imaginary time calculations using the discrete Lehmann representation](https://doi.org/10.21105/joss.06297), *J. Open Source Softw.* **9**, 6297 (2024).
- C. Berthod, [Piecewise: Flexible piecewise functions for fast integral transforms in Julia](https://doi.org/10.21105/joss.08329), *J. Open Source Softw.* **10**, 8329 (2025).
- M. Webb and S. Olver, [Spectra of Jacobi Operators via Connection Coefficient Matrices](https://doi.org/10.1007/s00220-021-03939-w), *Commun. Math. Phys.* **382**, 657–707 (2021).
- ApproxFun.jl: [documentation](https://juliaapproximation.github.io/ApproxFun.jl/stable/) and [source code](https://github.com/JuliaApproximation/ApproxFun.jl).
- T. A. Driscoll, N. Hale and L. N. Trefethen, eds., [Chebfun Guide](https://www.chebfun.org/docs/guide/), Pafnuty Publications, Oxford (2014).
