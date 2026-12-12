# Coverage of Green's function calculations

This inventory describes numerical capabilities. Compatibility with a particular solver workflow requires comparison at matched conventions, interpolation, cutoffs and tolerances.

| Calculation | Present in 0.1 | Further work |
|---|---|---|
| Equilibrium spectra | Complex poles, linear and Steffen continua, matrix measures with linear continua, moments, occupation and thermal integrals with finite-mass inverse-power tails | Uncertainty from tail models |
| NRG spectral processing | Native binary, HDF5 v1 and text input, twist averaging, fixed and adaptive broadening, streaming fixed-width binary processing, reproducible parallel batches, benchmarks, cell and interpolant thermal passes, mesh spacing checks, moment-preserving rebinning | Streaming adaptive widths and bounds on binning errors |
| Dispersion relations | Linear and cubic panels, cached batched Hilbert and KK transforms, weighted transforms through second order, bounded compact-spectrum expansion, inverse-power exterior densities, semicircular, chain and power-law bands | General singular densities |
| Imaginary time | Fermionic and bosonic spectral kernels, explicit static correlations, equal-time jumps, direct Fourier pair for both statistics, Matsubara subtraction through 17 moments | Accelerated transforms and extraction of degenerate contributions from Lehmann data |
| Time dependence | Retarded triangles, fixed-earlier-time transform, quench poles and TDNRG cells, lesser, greater and Keldysh tables, Wigner transforms, finite-window, equal-time and equilibrium fluctuation–dissipation checks, scalar Langreth products and contour Dyson equations with initial correlations, memory-cutoff diagnostics | Orbital matrices on the contour and memory-efficient storage |
| Self-energies and baths | Scalar and matrix Dyson pairs, symmetric estimators, scalar spectral reconstruction and clipping reports, weighted lattice hybridization, conditioning, gap and coincident residues, separation of declared self-energy poles, scalar pole jackknife errors | Uncertainty in matrix pole subspaces and residues |
| Matrix structure | Damping eigensystem and pointwise projection, uncertainty-weighted scalar, matrix and Nambu spectral reconstruction with positivity, moment and dispersion constraints, Nambu phase rotation, TRIQS blocks | Correlated fit metrics, further symmetry and basis tools |
| Uncertainty and interpretation | Paired jackknife through transforms, scalar and matrix Dyson operations and fits, named resolution shifts, secants, linear and cubic fits, interval scans, occupation and moment checks, threshold crossings and integrated distances | Covariance-weighted fits, conditional Friedel checks, tracking features across changes of resolution |
| Exchange | Scalar real-frequency, Matsubara and imaginary-time objects with mesh-checked operations and shared C++/Python text tables; Python TRIQS 4 native objects and HDFArchive | Direct C++ TRIQS interface and additional mesh types |

Future solver adoption requires independent reference cases for each supported path. In particular, the accuracy of a quadrature on the represented function is distinct from the accuracy of the physical model used to complete missing data.
