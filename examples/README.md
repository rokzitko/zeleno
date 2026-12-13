# Worked examples

Each directory contains a calculation, its inputs, a derivation or independent check and numerical reference values. Energies are relative to the chemical potential unless specified; $\hbar=k_{\rm B}=1$. Start with the two-band semiconductor to find a bound state, or with the spectral sum rules if you have a table of densities.
After installing Zeleno, change to the directory of interest and run `python example.py`.
To find a program that calls a specific routine, search the [operation index](operations.md).
For standard-library C++ examples, from the same directory run

```sh
c++ -std=c++20 -I../../include example.cpp -o /tmp/zeleno-example
/tmp/zeleno-example
```

To build all C++ examples including the Eigen calculations, configure from the repository root:

```sh
cmake -S . -B build -DZELENO_BUILD_EXAMPLES=ON -DZELENO_WITH_EIGEN=ON
cmake --build build
```

For instance run `../../build/example_matrix-dyson` from `examples/matrix-dyson/`. For Python with Eigen install from the repository root with `python -m pip install . -Ccmake.define.ZELENO_WITH_EIGEN=ON`; for the NRG file example install `h5py` or the `hdf5` extra.

The numerical rows follow `reference.dat` in column order. Lines beginning with `#` are supplementary diagnostics. Values in the explanations are rounded. Change one parameter at a time and compare with the limiting cases before applying the same procedure to solver data.

## Bound states, gaps and lattice spectra

| I want to… | Example | Interfaces |
|---|---|---|
| Locate an impurity pole between two bands | [Two-band semiconductor](hard-gap/) | C++, Python |
| Find states outside a reservoir and recover the sum rule | [Finite-band resonant level](bound-level/) | C++, Python |
| Follow a magnetic impurity through a zero-energy crossing | [Yu–Shiba–Rusinov states](shiba/) | C++, Python |
| Measure charge transfer across an insulating gap | [Ionic chain](ionic-chain/) | C++, Python |
| Distinguish a van Hove peak from a flat band | [Chain, square and Lieb DOS](lattice-dos/) | C++, Python |
| Find the impurity bath at a van Hove singularity | [Square-lattice bath](square-bath/) | C++, Python |
| Separate a flat band from two logarithmic saddles | [Lieb lattice in imaginary time](lieb-flat/) | C++, Python |
| Integrate a squared logarithm near half filling | [Body-centered cubic lattice](bcc-peak/) | C++, Python |
| Resolve a logarithmic saddle without broadening | [Square-lattice DOS](square-saddle/) | C++, Python |

## Essentials

Both programs write plain text: use `python example.py > curve.dat` or redirect the executable in the same way. To regenerate the independent numerical table, run `python reference.py` in the calculation directory (NumPy and, where indicated, mpmath). The checked-in inputs suffice to run either program.

| I want to… | Example | Interfaces |
|---|---|---|
| Check a file and integrate the occupied weight | [Spectral sum rules](read-spectrum/) | C++, Python |
| Predict a resonance width and occupation | [Resonant level](resonant-level/) | C++, Python |
| Compute both retarded components from a density | [Retarded propagator](retarded/) | C++, Python |
| Quantify missing tails on an entire KK grid | [Finite-window dispersion](kk-grid/) | C++, Python |
| Sample an asymmetric band at imaginary frequencies | [Density to Matsubara](density-iw/) | C++, Python |
| Recover the occupation from thermal endpoints | [Density to imaginary time](density-tau/) | C++, Python |
| Transform a positive-frequency solver file and return | [Matsubara round trip](iw-roundtrip/) | C++, Python |
| Extract a small self-energy from two propagators | [Dyson cancellation](dyson-grid/) | C++, Python |
| Turn line weights into continuous curves | [Three broadening kernels](broaden-lines/) | C++, Python |
| Average twists before computing observables | [NRG to occupation](nrg-observables/) | C++, Python |
| Update the bath and Weiss field once | [Bethe DMFT step](bethe-step/) | C++, Python |
| Resolve two hybridized orbitals | [Coupled orbitals](matrix-orbitals/) | C++, Python with Eigen |
| Separate an oscillator from a static correlation | [Bosonic Fourier pair](oscillator/) | C++, Python |
| Infer a residue from noisy real-axis measurements | [Fit-window dependence](measured-sigma/) | C++, Python |

## Equilibrium Green's functions

| I want to… | Example | Interfaces |
|---|---|---|
| Keep coordinates and statistics through Dyson and Fourier steps | [Sampled functions](sampled/) | C++, Python |
| Integrate a continuum and two bound states | [Mixed spectrum](mixed-spectrum/) | C++, Python |
| Compare analytic and tabulated lattice densities | [Three band shapes](band-shapes/) | C++, Python |
| Distinguish a hard gap from a linear pseudogap | [Threshold scan](gap-test/) | C++, Python |
| Reconstruct the real part from the imaginary part | [Asymmetric band](kramers-kronig/) | C++, Python |
| Transform imaginary-time data and include moments | [Hubbard atom](hubbard-atom/) | C++, Python |
| Test both Fourier directions against a known level | [Moment convergence](moment-convergence/) | C++, Python |
| Resolve a singular edge and a static Bose fluctuation | [Thermal kernels](thermal-edge/) | C++, Python |
| Exchange a nonuniform mesh through HDF5 | [TRIQS archive](triqs/) | Python with TRIQS 4 |

## NRG postprocessing

| I want to… | Example | Interfaces |
|---|---|---|
| Read binary and HDF5 bins and check streaming broadening | [Two views of one spectrum](nrg-files/) | C++, Python with h5py |
| Compare NRG crossover prescriptions after twist averaging | [NRG crossover](nrg-crossover/) | C++, Python |
| Compare two thermal smoothing prescriptions on a coarse grid | [Triangular density](thermal-mesh/) | C++, Python |
| Thermally broaden a narrow line and an elastic pole | [Adaptive NRG](nrg-adaptive/) | C++, Python |

## DMFT and impurity calculations

| I want to… | Example | Interfaces |
|---|---|---|
| Check the stability of a quasiparticle fit | [Fermi liquid](low-energy/) | C++, Python |
| Locate noncausal damping before clipping | [Self-energy estimators](estimator-comparison/) | C++, Python |
| Extract a hybridization without subtracting large terms | [Asymmetric dimer](hybridization/) | C++, Python |
| Separate a bath pole from the continuous weight | [Gapped bands](gapped-bands/) | C++, Python |
| Subtract a local self-energy pole from an inverse residue | [Pole separation](pole-separation/) | C++, Python |
| Estimate errors in a pole position and residue | [Bath pole from paired bins](bath-pole/) | C++, Python |

## Gaps, superconductors and bound states

| I want to… | Example | Interfaces |
|---|---|---|
| Complete a local continuum with a Dyson pole | [Subgap end state](subgap-state/) | C++, Python |
| Integrate divergent coherence peaks | [BCS chain](bcs-chain/) | C++, Python |
| Resolve the particle and hole weights of an impurity | [Andreev bound states](matrix-andreev/) | C++, Python with Eigen |
| Replace isolated lines by finite-width bands | [Magnetic impurity bands](impurity-band/) | C++, Python |
| Track the closing of the excitation gap | [Gap closing](gap-closing/) | C++, Python |
| Combine layers with different thresholds | [Superconducting heterostructure](heterostructure/) | C++, Python |
| Check normal and anomalous weight in a gap | [Nambu sum rules](matrix-subgap/) | C++, Python with Eigen |

## Matrix and superconducting systems

| I want to… | Example | Interfaces |
|---|---|---|
| Detect a negative damping eigenvalue | [Matrix causality](matrix/) | C++, Python with Eigen |
| Restore paired particle and hole weights | [Singlet projectors](matrix-nambu/) | C++, Python with Eigen |
| Check orbital coherence and bosonic thermal tails | [Matrix completion](matrix-thermal/) | C++, Python with Eigen |
| Recover a degenerate matrix bath pole | [Two impurity orbitals](matrix-poles/) | C++, Python with Eigen |
| Find a bath pole at a local spectral line | [Coincident pole and zero](matrix-coincidence/) | C++, Python with Eigen |
| Diagnose a well-conditioned solve with an inaccurate bath | [Two-orbital dimer](matrix-bath/) | C++, Python with Eigen |
| Compare matrix Dyson and equation-of-motion estimates | [Auxiliary level](matrix-dyson/) | C++, Python with Eigen |

## Nonequilibrium calculations

| I want to… | Example | Interfaces |
|---|---|---|
| Keep initial correlations in a Dyson equation | [Hubbard interaction quench](contour/) | C++, Python |
| Check a thermal distribution at fixed retarded function | [Fluctuation–dissipation test](fluctuation/) | C++, Python |
| Test memory truncation in a causal evolution | [Coherent bath](memory/) | C++, Python |
| Calculate a transient spectrum with negative weight | [Two-site quench](quench/) | C++, Python |
| Separate time-step errors from finite-window effects | [Wigner transform after a quench](wigner/) | C++, Python |

## Advanced numerical analysis

| I want to… | Example | Interfaces |
|---|---|---|
| Fit positive residues with two known moments | [Constrained reconstruction](reconstruction/) | C++, Python |
| Reuse a transform on a fixed lattice DOS | [Batched propagators](batch/) | C++, Python |
| Include the unmeasured part of a band explicitly | [Inverse-square tails](spectral-tail/) | C++, Python |
| Compute an energy-weighted transform at large frequencies | [Cubic band](weighted-band/) | C++, Python |
| Propagate correlated errors through a ratio | [Paired bins](jackknife/) | C++, Python |
| Propagate Green's function errors through Dyson inversion and fitting | [Quasiparticle errors](fit-errors/) | C++, Python |
| Separate binning, interpolation, width and tail sensitivity | [Spectral resolution](resolution/) | C++, Python |

From the project root, `python examples/check.py` compares basic Python outputs to `reference.dat` and runs the Python listings in the reference chapters. Add `--matrix`, `--hdf5` or `--triqs` for the corresponding installed features. Add `--cpp-dir build` to check the compiled examples and compile and run the C++ chapter listings. TRIQS exchange is the only Python-only calculation. The matrix examples require Eigen in both interfaces; only the Python version of `nrg-files` needs h5py.
