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

## Related software

**[TRIQS](https://triqs.github.io/triqs/latest/)** represents Green's functions on meshes and provides tools for interacting quantum systems, including impurity solvers and DMFT applications. A solver can use the Matsubara values of a Zeleno propagator. Keeping the original spectral measure also gives access to the individual residues and band weights. The [TRIQS archive example](../examples/triqs/) illustrates the exchange of sampled data.

**[GfTool](https://gftools.readthedocs.io/en/stable/)** provides analytical Green's functions for several lattices. Its [Lieb-lattice Green's function](https://gftools.readthedocs.io/en/stable/generated/gftool.lattice.lieb.gf_z.html) includes the flat-band pole. Its [density of states](https://gftools.readthedocs.io/en/stable/generated/gftool.lattice.lieb.dos.html) returns the dispersive part, which integrates to $2/3$; the user adds the delta peak separately in spectral integrals.

In the [Zeleno calculation](../examples/lieb-flat/), `Pole(0, 1/3)` and the two logarithmic van Hove singularities belong to the same `Spectrum`. The pole contributes $1/3$ to the zeroth moment, $1/(3z)$ to the Green's function and exactly $1/6$ to $-G(\beta/2)$ at half filling. Removing the pole with `without_poles()` isolates the dispersive contribution to all three quantities.

**[Piecewise.jl](https://christopheberthod.github.io/Piecewise.jl/dev/)** fits functions on intervals using combinations of elementary formulas, including logarithms and power laws. **[PiecewiseHilbert.jl](https://christopheberthod.github.io/Piecewise.jl/dev/hilbert.html)** supplies analytic primitives for their Hilbert transforms and uses moments at large frequencies. Berthod's square-lattice example subtracts the logarithmic singularity before fitting the remainder. Zeleno's [square-lattice bath](../examples/square-bath/) illustrates how to retain an energy-dependent prefactor multiplying the logarithm.

**[SpectralMeasures.jl](https://github.com/JuliaApproximation/SpectralMeasures.jl)** computes spectral measures and resolvents of structured self-adjoint operators. For a Jacobi operator, discrete eigenvalues can give delta functions alongside a continuous band. In Zeleno the user can supply these weights and bands directly, without specifying the operator that generated them.

**[ApproxFun.jl](https://juliaapproximation.github.io/ApproxFun.jl/stable/)** provides a general framework for approximating functions and working with operators. Its [weighted spaces](https://juliaapproximation.github.io/ApproxFun.jl/stable/library/) include `JacobiWeight` and `LogWeight`. Zeleno uses the same idea of separating a known singular factor from a regular function, with the latter tabulated on the energy mesh of each band.

## References

- O. Parcollet *et al.*, [TRIQS: A toolbox for research on interacting quantum systems](https://doi.org/10.1016/j.cpc.2015.04.023), *Comput. Phys. Commun.* **196**, 398–415 (2015).
- A. Weh and A. Östlin, [GfTool](https://doi.org/10.5281/zenodo.4744545), Zenodo.
- C. Berthod, [Piecewise: Flexible piecewise functions for fast integral transforms in Julia](https://doi.org/10.21105/joss.08329), *J. Open Source Softw.* **10**, 8329 (2025).
- M. Webb and S. Olver, [Spectra of Jacobi Operators via Connection Coefficient Matrices](https://doi.org/10.1007/s00220-021-03939-w), *Commun. Math. Phys.* **382**, 657–707 (2021).
- ApproxFun.jl: [documentation](https://juliaapproximation.github.io/ApproxFun.jl/stable/) and [source code](https://github.com/JuliaApproximation/ApproxFun.jl).
