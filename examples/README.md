# Worked examples

Each example treats a specific physical problem and includes the input data, a derivation or independent check, and numerical reference values. Unless otherwise specified, energies are measured from the chemical potential and $\hbar=k_{\rm B}=1$. Start with **[Green's function algebra](gf-algebra/)** to construct and invert a propagator, then work through a **[DMFT update](lattice-dmft/)**. The [operation index](operations.md) lists the calculations that use each routine.

![Local DOS at the highlighted site of a dimerized chain in the bulk and at the two possible terminations.](../docs/figures/chain-ends.png)

In the dimerized chain the weaker hopping $t$ is half the stronger one $u$. The two terminations have identical continuum thresholds, but only the weak first bond supports an end state. Its residue is $1-(t/u)^2=3/4$. Throughout the examples, numbers next to spectral arrows denote integrated weights.

Each calculation is implemented in C++ and Python, except for the TRIQS example, which uses Python alone. The tables indicate any additional requirements. After installation of Zeleno the command `python example.py` runs the calculation in the corresponding directory. The C++ programs without Eigen require only the standard library:

```sh
c++ -std=c++20 -I../../include example.cpp -o /tmp/zeleno-example
/tmp/zeleno-example
```

All C++ examples, including those requiring Eigen, can be built from the repository root:

```sh
cmake -S . -B build -DZELENO_BUILD_EXAMPLES=ON -DZELENO_WITH_EIGEN=ON
cmake --build build
```

The executable `../../build/example_matrix-dyson`, for example, runs in `examples/matrix-dyson/`. Matrix calculations require Eigen in both interfaces. The Python installation command from the repository root is `python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`. The `hdf5` extra installs `h5py` for reading NRG spectra.

The numerical output follows the column order of `reference.dat`. Lines beginning with `#` contain supplementary diagnostics. The values quoted in the text are rounded.

## Green's function algebra and DMFT

| Calculation | C++ and Python example |
|---|---|
| Invert a Dyson denominator and recover its bath | [Green's function algebra](gf-algebra/) |
| Extract a Mott pole and check the equal-time jump | [Hubbard atom](hubbard-atom/) |
| Double occupancy and particle-hole excitations | [Atomic response](atomic-response/) |
| Update the Weiss field for a semicircle | [Bethe DMFT step](bethe-step/) |
| Follow the metal-insulator transition | [Falicov–Kimball fixed point](falicov-kimball/) |
| Compose the lattice resolvent with a trial self-energy | [General lattice DMFT](lattice-dmft/) |
| Resolve a pole and continuum of the inverse | [Gapped bands](gapped-bands/) |
| Invert noncommuting orbital matrices | [Two-orbital DMFT](matrix-dmft/) (Eigen) |
| Work directly with complex solver tables | [Sampled functions](sampled/) |

## Singular inverses, diagrams and finite baths

| Question | Calculation |
|---|---|
| Does a zero in a pseudogap give a delta function? | [Inverse of a pseudogap](soft-zero/) |
| Which bath levels couple to the impurity? | [Rank loss in a block chain](matrix-block-chain/) (Eigen) |
| Where does the zero-transfer weight go? | [Diagrams for a single level](local-diagrams/) |
| Which orbital indices refer to holes? | [Interference at a complex vertex](matrix-vertex/) (Eigen) |
| Can two causal samples belong to one spectrum? | [Pick and moment tests](causal-samples/) |
| Which residues fit complex data at fixed total weight? | [Fit to frequency samples](spectral-fit/) |
| What do imaginary frequencies imply about a line and an occupation? | [Observable bounds](spectral-bounds/) |
| How does eliminating an orbital affect a derivative? | [Downfolding a dimer](matrix-downfold/) (Eigen) |
| How many lines give a prescribed accuracy? | [Controlled bath compression](controlled-bath/) |

## Bound states, gaps and lattice spectra

| Physical problem | Example |
|---|---|
| Impurity bound state in a band gap | [Two-band semiconductor](hard-gap/) |
| Spectral weight outside the band | [Finite-band resonant level](bound-level/) |
| Zero-energy crossing of magnetic subgap states | [Yu–Shiba–Rusinov states](shiba/) |
| Charge transfer between sublattices | [Ionic chain](ionic-chain/) |
| Resolution dependence of DOS singularities | [Chain, square and Lieb DOS](lattice-dos/) |
| Low-energy weight and Green's function | [Power-law singularities and pseudogaps](power-law/) |
| Hybridization at a van Hove singularity | [Square-lattice bath](square-bath/) |
| Flat-band contribution to the midpoint | [Lieb lattice in imaginary time](lieb-flat/) |
| Integrated weight of a squared logarithm | [Body-centered cubic lattice](bcc-peak/) |
| Unbroadened DOS near a saddle point | [Square-lattice DOS](square-saddle/) |

## Equilibrium observables

The programs write plain text, which can be redirected to a file, e.g., `python example.py > curve.dat`. In this group `python reference.py` regenerates the independent reference table using NumPy and, where indicated, mpmath.

| Physical problem | Example |
|---|---|
| Normalization and occupation | [Spectral sum rules](read-spectrum/) |
| Resonance width and occupation | [Resonant level](resonant-level/) |
| Real and imaginary parts from a spectral density | [Retarded propagator](retarded/) |
| Cutoff error in the Kramers–Kronig integral | [Finite-window dispersion](kk-grid/) |
| Imaginary-frequency propagator of an asymmetric band | [Density to Matsubara](density-iw/) |
| Equal-time limits and occupation | [Density to imaginary time](density-tau/) |
| Fourier inversion from positive frequencies | [Matsubara round trip](iw-roundtrip/) |
| High-frequency self-energy from Dyson inversion | [Dyson cancellation](dyson-grid/) |
| Broadening of discrete transitions | [Three broadening kernels](broaden-lines/) |
| Twist-averaged occupation | [NRG to occupation](nrg-observables/) |
| Orbital mixing and level repulsion | [Coupled orbitals](matrix-orbitals/) (Eigen) |
| Static and dynamical bosonic correlations | [Bosonic Fourier pair](oscillator/) |
| Quasiparticle residue from noisy data | [Fit-window dependence](measured-sigma/) |

## Spectral integrals and Fourier transforms

| Physical problem | Example |
|---|---|
| Occupation of a continuum and two bound states | [Mixed spectrum](mixed-spectrum/) |
| Imaginary-axis signatures of the lattice DOS | [Three band shapes](band-shapes/) |
| Hard gap and linear pseudogap | [Threshold scan](gap-test/) |
| Principal value at a spectral maximum | [Asymmetric band](kramers-kronig/) |
| Discretization and truncation in Fourier transforms | [Moment convergence](moment-convergence/) |
| Singular threshold and static Bose fluctuation | [Thermal kernels](thermal-edge/) |
| Nonuniform frequency mesh in HDF5 | [TRIQS archive](triqs/) (Python, TRIQS 4) |

## Broadening of NRG spectra

| Physical problem | Example |
|---|---|
| Elastic weight in binary and HDF5 data | [NRG spectral files](nrg-files/) (h5py in Python) |
| Normalization at the thermal crossover | [NRG crossover](nrg-crossover/) |
| Quadrature error in thermal convolution | [Triangular density](thermal-mesh/) |
| Narrow inelastic transition and elastic pole | [Adaptive NRG](nrg-adaptive/) |

## DMFT and impurity calculations

| Physical problem | Example |
|---|---|
| Resolution of the scattering rate | [Fermi liquid](low-energy/) |
| Causality before damping correction | [Self-energy estimators](estimator-comparison/) |
| High-frequency hybridization function | [Asymmetric dimer](hybridization/) |
| Logarithmic discretization and Gaussian quadrature | [From bath levels to a chain](bath-chain/) |
| Coincident bath and self-energy poles | [Pole separation](pole-separation/) |
| Covariance of pole position and residue | [Bath pole from paired bins](bath-pole/) |

## Surface states and superconducting gaps

| Physical problem | Example |
|---|---|
| Local spectral weight of a surface state | [Subgap end state](subgap-state/) |
| Coherence peaks and outer band edges | [BCS chain](bcs-chain/) |
| Electron and hole weights on a quantum dot | [Andreev bound states](matrix-andreev/) (Eigen) |
| Narrow-band limit of subgap excitations | [Magnetic impurity bands](impurity-band/) |
| Overlap of subgap bands | [Gap closing](gap-closing/) |
| Layer-dependent tunneling thresholds | [Superconducting heterostructure](heterostructure/) |
| Normal and anomalous subgap weights | [Nambu sum rules](matrix-subgap/) (Eigen) |

## Matrix Green's functions

| Physical problem | Example |
|---|---|
| Negative spectral weight in an orbital superposition | [Matrix causality](matrix/) (Eigen) |
| Constrained fit of particle and hole residues | [Singlet projectors](matrix-nambu/) (Eigen) |
| Orbital coherence and bosonic high-energy tails | [Matrix completion](matrix-thermal/) (Eigen) |
| Rank of a degenerate hybridization residue | [Two impurity orbitals](matrix-poles/) (Eigen) |
| Bath pole at a local excitation energy | [Coincident pole and zero](matrix-coincidence/) (Eigen) |
| Cancellation in a matrix hybridization function | [Two-orbital dimer](matrix-bath/) (Eigen) |
| Matrix self-energy from mixed correlators | [Auxiliary level](matrix-dyson/) (Eigen) |
| Recover a complex hopping from many-body transitions | [Orbital Lehmann representation](matrix-lehmann/) (Eigen) |

## Nonequilibrium calculations

| Physical problem | Example |
|---|---|
| Initial correlations in the contour Dyson equation | [Hubbard interaction quench](contour/) |
| Thermal distribution at fixed retarded propagator | [Fluctuation–dissipation test](fluctuation/) |
| Finite memory in the evolution of a dimer | [Coherent bath](memory/) |
| Negative transient spectral weight | [Two-site quench](quench/) |
| Time step and observation interval | [Wigner transform after a quench](wigner/) |

## Numerical resolution and statistical errors

| Physical problem | Example |
|---|---|
| Positive residues subject to two sum rules | [Constrained reconstruction](reconstruction/) |
| Repeated Hilbert transforms in DMFT | [Batched propagators](batch/) |
| Contribution of unmeasured spectral tails | [Inverse-square tails](spectral-tail/) |
| High-frequency limit of a weighted transform | [Cubic band](weighted-band/) |
| Uncertainty of a ratio of correlators | [Paired bins](jackknife/) |
| Covariance of residue and scattering rate | [Quasiparticle errors](fit-errors/) |
| Binning, interpolation, linewidth and tail dependence | [Spectral resolution](resolution/) |

From the repository root, `python examples/check.py` compares the basic Python results with `reference.dat` and executes the Python listings in the reference chapters. The options `--matrix`, `--hdf5` and `--triqs` include calculations requiring the corresponding installed features. The option `--cpp-dir build` also checks the compiled examples and compiles and runs the C++ chapter listings.
