# Coverage of Green's function calculations

This inventory describes numerical capabilities. Compatibility with a particular solver workflow requires comparison at matched conventions, interpolation, cutoffs and tolerances.

| Calculation | Present in 0.1 | Further work |
|---|---|---|
| Equilibrium spectra | Complex poles, linear and Steffen continua, matrix measures with linear continua, moments, finite-temperature occupation | Declared tails and general equal-time constraints |
| NRG spectral processing | Native binary, HDF5 v1 and text input, twist averaging, fixed and adaptive broadening, thermal convolution | Streaming large bin sets, performance benchmarks and resolution diagnostics |
| Dispersion relations | Linear and cubic panels, weighted transforms through second order, bounded compact-spectrum expansion, analytic semicircular and chain densities | General singular densities and completion of unmeasured spectral tails |
| Imaginary time | Fermionic spectral kernel, direct Fourier pair for both statistics, two analytic moments | Higher-order and accelerated transforms, explicit degeneracy contributions from Lehmann data |
| Time dependence | Retarded triangular samples, fixed-earlier-time transform, quench poles and TDNRG cells | Lesser and greater functions, center-time transforms, systematic finite-window checks |
| Self-energies and baths | Scalar and matrix Dyson pairs, symmetric improved estimators, weighted lattice hybridization, mesh conditioning and cancellation reports, scalar and matrix gap residues, scalar pole jackknife errors | Coincident poles and zeros in different channels, separation of bath and self-energy poles |
| Matrix structure | Damping eigensystem and pointwise projection, Nambu phase rotation, TRIQS blocks | Global constrained repair with moment and dispersion constraints, symmetry and basis tools |
| Uncertainty and interpretation | Paired jackknife, fit-window comparison, occupation and moment checks, threshold crossings and integrated distances | Covariance-aware fits, conditional Friedel checks, feature stability under changes of resolution |
| Exchange | Python TRIQS 4 native objects and HDFArchive | Direct C++ TRIQS interface and additional mesh types |

Future solver adoption requires independent reference cases for each supported path. In particular, the accuracy of a quadrature on the represented function is distinct from the accuracy of the physical model used to complete missing data.
