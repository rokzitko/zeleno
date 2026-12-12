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
python examples/check.py --cpp-dir build --matrix
```

Without Eigen omit the CMake and pip Eigen settings and `--matrix`. TRIQS tests require a separate installation of TRIQS 4; see [Data exchange](docs/exchange.md). Run `python examples/check.py --triqs` in that environment. CI exercises these optional features in dedicated jobs.

The test extra includes `h5py` for synthetic NRG Ljubljana spectra. To compare both components of the fixed and adaptive kernels with an installed NRG Ljubljana `broaden` (2026.12), run:

```sh
ZELENO_NRG_BROADEN=/path/to/broaden python -m pytest -q tests/python/test_nrg.py
```

Only the executable comparison needs this variable. It uses temporary input and output directories.

## Solver compatibility

`python -m pytest -q tests/python/test_compatibility.py` is part of the ordinary test run. It uses synthetic inputs with reference values from NRG Ljubljana 2026.12 (`mats` and analytic Steffen `kk`) and Struktura 1.0.0 (the regular Kramers–Kronig residual). An independent Hubbard atom checks the scalar DMFT estimator, Dyson reconstruction, pole cancellation and spin normalization. It does not run a DMFT iteration loop.

To recheck the reference values against installed tools, set either or both optional variables below. `ZELENO_NRG_TOOLS` is a directory containing `mats` and `kk`. `ZELENO_STRUKTURA=1` requires an importable Struktura. A requested but unavailable comparison fails the test.

```sh
ZELENO_NRG_TOOLS=/path/to/nrg/tools ZELENO_STRUKTURA=1 \
  python -m pytest -q tests/python/test_compatibility.py
```

The inputs and all external calls are in the test. The tolerances allow double-precision rounding on these small grids, not a change of endpoint convention, damping normalization or tail model. The fixed and adaptive `broaden` comparisons above also cover binary HDF5 input.

## Numerical changes

First establish a reference independent of the implementation. For example, integrate an analytic density using high precision, use an exact identity or evolve a small Hamiltonian by diagonalization. Test both sides of branch cuts, negative energies, complex mixed correlators, nonuniform grids and the expected failures. State the origin of each tolerance. A transform followed by its inverse alone cannot check a sign convention shared by both.

Check dimensions, spin factors, zero modes, endpoint prescriptions, the order of operators and the basis. Include a small input and a reference result in a new example directory when adding a common operation. The examples should run with the installed package in a clean checkout.

## Documentation

Edit Markdown in `docs/` and the runnable examples in `examples/`. Use GitHub-compatible dollar-delimited math. The figure can be regenerated with the installed package and Matplotlib. The manual needs Pandoc, XeLaTeX, and the LaTeX `listings` package.

```sh
python -m pip install matplotlib "mkdocs<2" pymdown-extensions
python tools/plot_quench.py
python tools/manual.py
python -m mkdocs build --strict
```

Inspect the figure and the typeset pages, then include the regenerated `docs/zeleno.pdf` when changing the manual. The scripts do not need a solver, a network connection or external research data.
