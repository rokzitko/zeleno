# Worked examples

Each directory contains a short program, its inputs, a physical interpretation and numerical reference values.
After installing Zeleno, change to the directory of interest and run `python example.py`.
For C++ examples, from the same directory run

```sh
c++ -std=c++20 -I../../include example.cpp -o /tmp/zeleno-example
/tmp/zeleno-example
```

| I want to… | Example | Interfaces |
|---|---|---|
| Integrate a continuum and two bound states | [Mixed spectrum](mixed-spectrum/) | C++, Python |
| Reconstruct the real part from the imaginary part | [Asymmetric band](kramers-kronig/) | C++, Python |
| Fit positive residues with two known moments | [Constrained reconstruction](reconstruction/) | C++, Python |
| Restore paired particle and hole weights | [Singlet projectors](matrix-nambu/) | Python with Eigen |
| Reuse a transform on a fixed lattice DOS | [Batched propagators](batch/) | Python |
| Include the unmeasured part of a band explicitly | [Inverse-square tails](spectral-tail/) | Python |
| Compute an energy-weighted transform at large frequencies | [Cubic band](weighted-band/) | C++, Python |
| Extract a hybridization without subtracting large terms | [Asymmetric dimer](hybridization/) | C++, Python |
| Separate a bath pole from the continuous weight | [Gapped bands](gapped-bands/) | C++, Python |
| Subtract a local self-energy pole from an inverse residue | [Pole separation](pole-separation/) | C++, Python |
| Estimate errors in a pole position and residue | [Bath pole from paired bins](bath-pole/) | Python |
| Recover a degenerate matrix bath pole | [Two impurity orbitals](matrix-poles/) | Python with Eigen |
| Find a bath pole at a local spectral line | [Coincident pole and zero](matrix-coincidence/) | Python with Eigen |
| Diagnose a well-conditioned solve with an inaccurate bath | [Two-orbital dimer](matrix-bath/) | Python with Eigen |
| Compare NRG crossover prescriptions after twist averaging | [NRG crossover](nrg-crossover/) | C++, Python |
| Compare two thermal smoothing prescriptions on a coarse grid | [Triangular density](thermal-mesh/) | Python |
| Thermally broaden a narrow line and an elastic pole | [Adaptive NRG](nrg-adaptive/) | Python |
| Transform imaginary-time data and include moments | [Hubbard atom](hubbard-atom/) | C++, Python |
| Resolve a singular edge and a static Bose fluctuation | [Thermal kernels](thermal-edge/) | Python |
| Keep initial correlations in a Dyson equation | [Hubbard interaction quench](contour/) | Python |
| Calculate a transient spectrum with negative weight | [Two-site quench](quench/) | C++, Python |
| Separate time-step errors from finite-window effects | [Wigner transform after a quench](wigner/) | Python |
| Check the stability of a quasiparticle fit | [Fermi liquid](low-energy/) | Python |
| Locate noncausal damping before clipping | [Self-energy estimators](estimator-comparison/) | Python |
| Propagate correlated errors through a ratio | [Paired bins](jackknife/) | C++, Python |
| Propagate Green's function errors through Dyson inversion and fitting | [Quasiparticle errors](fit-errors/) | Python |
| Separate binning, interpolation, width and tail sensitivity | [Spectral resolution](resolution/) | Python |
| Detect a negative damping eigenvalue | [Matrix causality](matrix/) | Python with Eigen |
| Exchange a nonuniform mesh through HDF5 | [TRIQS archive](triqs/) | Python with TRIQS 4 |

From the project root, `python examples/check.py` compares the basic Python outputs to `reference.dat`.
Add `--matrix`, `--triqs` or `--cpp-dir build` for the corresponding installed features or compiled examples.
