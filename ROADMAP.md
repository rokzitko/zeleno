# Coverage of Green's function calculations

This inventory describes numerical capabilities. Compatibility with a particular solver workflow requires comparison at matched conventions, interpolation, cutoffs and tolerances.

| Calculation | Present in 0.1 | Further work |
|---|---|---|
| Equilibrium spectra | Complex poles, linear and Steffen continua, matrix measures with linear continua, moments, finite-temperature occupation | Thermal integrals for noncompact spectra and general equal-time constraints |
| NRG spectral processing | Native binary, HDF5 v1 and text input, twist averaging, fixed and adaptive broadening, cell and interpolant thermal passes, mesh spacing checks, moment-preserving rebinning | Streaming large bin sets, performance benchmarks and bounds on binning errors |
| Dispersion relations | Linear and cubic panels, weighted transforms through second order, bounded compact-spectrum expansion, explicit inverse-power exterior densities, analytic semicircular and chain densities | General singular densities and uncertainties from tail models |
| Imaginary time | Fermionic spectral kernel, direct Fourier pair for both statistics, two analytic moments | Higher-order and accelerated transforms, explicit degeneracy contributions from Lehmann data |
| Time dependence | Retarded triangles, fixed-earlier-time transform, quench poles and TDNRG cells, lesser, greater and Keldysh tables, Wigner transforms, finite-window, equal-time and equilibrium fluctuation–dissipation checks | Contour convolutions, initial correlations and memory-efficient storage |
| Self-energies and baths | Scalar and matrix Dyson pairs, symmetric estimators, scalar spectral reconstruction and clipping reports, weighted lattice hybridization, conditioning, gap and coincident residues, separation of declared self-energy poles, scalar pole jackknife errors | Uncertainty in matrix pole subspaces and residues |
| Matrix structure | Damping eigensystem and pointwise projection, Nambu phase rotation, TRIQS blocks | Global constrained repair with moment and dispersion constraints, symmetry and basis tools |
| Uncertainty and interpretation | Paired jackknife through transforms, scalar and matrix Dyson operations and fits, named resolution shifts, secants, linear and cubic fits, interval scans, occupation and moment checks, threshold crossings and integrated distances | Covariance-weighted fits, conditional Friedel checks, tracking features across changes of resolution |
| Exchange | Python TRIQS 4 native objects and HDFArchive | Direct C++ TRIQS interface and additional mesh types |

Future solver adoption requires independent reference cases for each supported path. In particular, the accuracy of a quadrature on the represented function is distinct from the accuracy of the physical model used to complete missing data.
