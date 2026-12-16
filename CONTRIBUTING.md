# Building and validating Zeleno

The basic library requires C++20. No dependencies are fetched when running CMake.
Install CMake 3.25 or newer and doctest 2.4 or newer for the tests. Eigen 3.4 is optional.
Set `CMAKE_PREFIX_PATH` to the installation prefixes if these are outside the default search paths.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PWD/build/install" \
  -DZELENO_BUILD_TESTS=ON -DZELENO_BUILD_EXAMPLES=ON -DZELENO_WITH_EIGEN=ON
cmake --build build --parallel 2
ctest --test-dir build --output-on-failure --no-tests=error
cmake --install build
cmake -S tests/consumer -B build/consumer -DCMAKE_PREFIX_PATH="$PWD/build/install"
cmake --build build/consumer
build/consumer/consumer
```

In a Python virtual environment:

```sh
python -m pip install '.[test]' -Ccmake.define.ZELENO_WITH_EIGEN=ON
python -m pytest -q tests/python
python examples/check.py --cpp-dir build --matrix --hdf5
python -m pytest -q tests/workflows
python -m zeleno.validate --json
```

Without Eigen omit the CMake and pip Eigen settings and `--matrix`. TRIQS tests require a separate installation of TRIQS 4; see [Data exchange](docs/exchange.md). Run `python examples/check.py --triqs` in that environment. CI exercises these optional features in dedicated jobs.

The test extra includes `h5py` for synthetic NRG Ljubljana spectra. To compare both components of the fixed and adaptive kernels with an installed NRG Ljubljana `broaden` (2026.12), run:

```sh
ZELENO_NRG_BROADEN=/path/to/broaden python -m pytest -q tests/python/test_nrg.py
```

Only the executable comparison needs this variable. It uses temporary input and output directories. The case with `-a` requires a `broaden` that leaves the gap free of lines beyond the accumulation point (see [NRG spectra](docs/nrg.md#fixed-logarithmic-width-and-thermal-crossover)). Older builds differ at the mesh points inside the gap.

## Solver compatibility

The [scientific validation suite](docs/validation.md) reads the installed `nrg.npz` and `cthyb.npz` without invoking either solver. CI publishes the JSON report for each library build. See [regenerating solver measurements](benchmarks/README.md) for the model, versions, parameters and independent-run commands. Use `python -m zeleno.validate --data-dir new-data` to compare a fresh pair of measurements before updating the packaged files.

`python -m pytest -q tests/python/test_compatibility.py` is part of the ordinary test run. It uses synthetic inputs with reference values from NRG Ljubljana 2026.12 (`mats` and analytic Steffen `kk`) and Struktura 1.0.0 (the regular Kramers–Kronig residual). An independent Hubbard atom checks the scalar DMFT estimator, Dyson reconstruction, pole cancellation and spin normalization. It does not run a DMFT iteration loop.

To recheck the reference values against installed tools, set either or both optional variables below. `ZELENO_NRG_TOOLS` is a directory containing `mats` and `kk`. `ZELENO_STRUKTURA=1` requires an importable Struktura. A requested but unavailable comparison fails the test.

```sh
ZELENO_NRG_TOOLS=/path/to/nrg/tools ZELENO_STRUKTURA=1 \
  python -m pytest -q tests/python/test_compatibility.py
```

The inputs and all external calls are in the test. The tolerances allow double-precision rounding on these small grids, not a change of endpoint convention, damping normalization or tail model. The fixed and adaptive `broaden` comparisons above also cover binary HDF5 input.

## Performance

Run `python tools/benchmark.py --points 6310 --bins 100000 --workers 4` after installing the Python package. For a quick check use `--points 400 --bins 2000`. The benchmark generates a deterministic two-sided logarithmic frequency grid, a smooth narrow resonance tabulated with Steffen interpolation, and native binary bins in a temporary directory. It compares all complex output points to direct panel integration, checks identical serial and parallel results, and measures wall times and peak process memory. Streaming uses at most 513 output frequencies. No solver files are needed.

One macOS arm64 run with the default sizes took 4.74 s for direct integration, 0.166 s for plan construction, then 0.253 s for one cached evaluation or 0.063 s with four workers. The largest absolute difference from direct integration was $1.08\times10^{-15}$. Streaming broadening took 3.10 s with one worker and 0.62 s with four. Peak resident memory for the Python process was 39.6 MiB, including NumPy. These single-run timings illustrate the setup cost and depend on compiler, hardware and mesh. Check accuracy independently of speed. CI tests numerical agreement without timing thresholds.

## Numerical changes

First establish a reference independent of the implementation. For example, integrate an analytic density using high precision, use an exact identity or evolve a small Hamiltonian by diagonalization. Test both sides of branch cuts, negative energies, complex mixed correlators, nonuniform grids and the expected failures. State the origin of each tolerance. A transform followed by its inverse alone cannot check a sign convention shared by both.

Check dimensions, spin factors, zero modes, endpoint prescriptions, the order of operators and the basis. Include a small input and a reference result in a new example directory when adding a common operation. The examples should run with the installed package in a clean checkout.

## Documentation

The public signatures, scientific docstrings and worked calls generate `docs/api.md`. From an installed Eigen build with Python 3.12, run `python tools/api.py --write` after updating the operation index. The checker without `--write` verifies the generated chapter. Use `tools/api.py` for shared conventions and edit the binding or Python docstrings for individual definitions. Stubs are generated at build time for the installed feature set.

Edit Markdown in `docs/` and the runnable examples in `examples/`. Use GitHub-compatible dollar-delimited math. List each calculation once in `examples/README.md`: this determines the order of the worked chapters in both the PDF and MkDocs. For each one specify the physical question and conventions, input columns, an equation or independent derivation, expected numbers and their interpretation. Distinguish numerical shifts from statistical errors. Use the `matrix` prefix for examples requiring Eigen. The manual needs Pandoc, XeLaTeX and the LaTeX `listings`, `fancyhdr`, `float` and `needspace` packages.

`examples/check.py` also runs each fenced Python listing in `README.md` and `docs/*.md` in a fresh interpreter from the repository root. The exchange chapter runs with `--triqs`. With `--cpp-dir build`, the checker compiles each C++ chapter listing with `CXX` (default `c++`) and runs it separately. Keep these listings self-contained with the standard-library build. The chapter check tests execution; the comparison with `reference.dat` applies to the worked programs.

`tests/workflows/test_files.py` follows physical data across several operations. It checks spectral sum rules and dispersion, a surface bound state and its contribution to half filling, solver Fourier transforms, binary twist averages, a lattice-to-impurity update, damping and fit resolution, the static Bose weight and coupled-orbital occupation. `tests/workflows/test_reproduction.py` regenerates example inputs and independent reference tables in temporary directories. These checks complement the operation inventory: touching a routine does not establish that a workflow produces the right observable.

With CPython 3.12 or later, the Eigen-enabled bindings and h5py, `python tools/example_coverage.py --write` rebuilds `examples/operations.md`. Run without `--write` to check it. The audit traces direct Python function and method calls from the examples (including evaluation by `__call__`). It checks optional TRIQS calls in the exchange script and scans C++ sources for `zeleno::` functions and methods on explicitly typed variables. For instance, use `const zeleno::TwoTime r = ...` if `r` is the only example of a method. Calls on temporaries or `auto` variables can be missed. The header scan assumes free functions in column zero and public methods indented by two spaces, outside `detail`; update it for new declaration styles. Overloads count once. The reference check looks for function, type and method names in code spans and blocks of `docs/*.md`, independently of the worked programs. It does not assess interpretation, argument variants, accessors or numerical accuracy.

```sh
python -m pip install matplotlib "mkdocs>=1.6,<2" pymdown-extensions
python tools/plot_spectra.py
python tools/plot_gf.py
python tools/plot_solvers.py
python tools/plot_spectral.py
python tools/plot_essentials.py
python tools/plot_bands.py
python tools/plot_impurity.py
python tools/plot_gaps.py
python tools/plot_matrix.py
python tools/plot_dynamics.py
python tools/plot_diagnostics.py
python tools/plot_validation.py
python tools/plot_quench.py
python tools/plot_gap.py
python tools/manual.py
python -m mkdocs build --strict
```

The opening of `docs/index.md` up to its first `##` heading supplies the PDF cover. The plotting scripts use the installed Eigen-enabled package, NumPy, Matplotlib and the public example tables and equations. The checked-in images suffice for building the manual and website. Each worked calculation uses `docs/figures/<directory>.png`; `tools/plot_common.py` defines the shared plotting conventions. Label discrete lines by integrated residue and specify any display broadening separately from the physical linewidth.

For long tables include `generate.py` for inputs and `reference.py` for independently calculated outputs in the example directory. Run them there with NumPy and mpmath. The manuals excerpt tables longer than 16 lines and print the programs in full. Inspect the figures and the typeset pages, then include the regenerated `docs/zeleno.pdf` when changing the manual. These builds do not need a solver, a network connection or external research data.

GitHub processes Markdown before typesetting the mathematics. End each matrix row at `\\` and start the next row on a new line. Use `\ast` for convolution and `\thinspace` for spacing. Asterisks and underscores can otherwise turn parts of a formula into italics. To run the separate online CI check, use `python tools/check_github_math.py` with an authenticated GitHub CLI. It sends the tracked Markdown files to GitHub's preview API and compares the formulas passed to the renderer with the source.
