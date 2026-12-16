# Reproducing the Anderson impurity measurements

For an offline check install Zeleno and run `python -m zeleno.validate`. The [validation chapter](../docs/validation.md) derives the observables, reports the discrepancies and explains the error budgets. The generator [impurity.py](impurity.py) uses the solvers directly and does not import Zeleno.

## Fresh measurements

Run from the repository root with Python 3.12 and NumPy. For NRG install [NRG Ljubljana](https://github.com/rokzitko/nrgljubljana) 2026.12 with the native `nrginit++` and `nrg` executables on `PATH`. For CT-HYB use a separate conda-forge environment. The following commands run each solver serially and leave the installed reference data intact:

```sh
mkdir new-data
VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python benchmarks/impurity.py nrg new-data/nrg.npz > new-data/nrg.log
conda create --prefix "$PWD/build-cthyb-env" --override-channels -c conda-forge \
  python=3.12 triqs=4.0.2 triqs_cthyb=4.0.1 numpy
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  build-cthyb-env/bin/python benchmarks/impurity.py cthyb new-data/cthyb.npz
python -m zeleno.validate --data-dir new-data --json > new-data/validation.json
```

Skip environment creation if the packages are already installed. Use one process, without `mpirun`. Each output archive must have a new filename. The generator uses temporary NRG working directories, copies the individual measurements and writes the archive only after all calculations finish. The last command uses the Python installation with Zeleno, which needs neither solver. Different numerical libraries, solver builds or random-number implementations can change the results.

## Conventions and stored arrays

The flat band has half-width one, $\Gamma=-\mathrm{Im}\thinspace\Delta^R=0.1$ inside the band, $U=0.6$, $\epsilon_d=-U/2$, $\mu=0$, $\beta=128$. NRG's `delta=0` is the detuning from symmetry. TRIQS `Flat(1.)` has unit area, so its coefficient in $\Delta$ is $2\Gamma/\pi$. Both archives contain `U`, `gamma`, `beta` and `omega` (eight positive angular frequencies). `iw` contains complex Green's functions, not frequencies. Load with `numpy.load` without pickle.

**NRG.** The complete `param` file is in the script. It uses `symtype=QS`, `discretization=Z`, `Lambda=2`, `Nmax=26`, `keep=800` multiplets, `fdm=true`, `fdmmats=true`, `fdmexpv=true`, `mats=8`, `savebins=true`, `bins=300`, `emin=1e-10` and `broaden=false`. The logged defaults include `diagratio=1`, `keepenergy=-1`, `keepmin=0`, `safeguard=1e-5` and `safeguardmax=200`. No independent energy cutoff was applied. The near-degeneracy safeguard gave 800–805 retained multiplets on the 22 truncated shells per twist.

- `twists`: $z=(1/4,1/2,3/4,1)$, with equal weights.
- `bins0` through `bins3`: energy and integrated per-spin weight from `spec_FDM_dens_A_d-A_d.bin`. The four tables contain 4,890, 4,932, 4,974 and 5,004 rows. Negative weights are retained.
- `iw[twist,frequency]`: direct `spec_FDMmats_dens_A_d-A_d.dat` measurements.
- `thermo[twist,observable]`: `customfdm` values of $\langle N_d\rangle,\langle N_d^2\rangle$ for the **total** impurity charge.

**CT-HYB.** The solver uses `n_iw=512`, `n_tau=4097`, `n_cycles=100000`, `n_warmup_cycles=5000`, `length_cycle=50`, `measure_density_matrix=True` and `use_norm_as_weight=True`. The archived run emitted a serial MPI-environment warning and one `Insert error : recovering ...` message. All 16 chains completed, each with average sign one.

- `seeds`: $83102+7919j$ for $j=0,\ldots,15$.
- `iw[seed,spin,frequency]`: `G_iw_raw` for `up,dn` before spin averaging.
- `thermo[seed,observable]`: density-matrix traces of $n_\uparrow,n_\downarrow,n_\uparrow n_\downarrow$.
- `sign[seed]`: average sign. A seed is a single statistical observation for all comparisons, including spin differences.

For the distributed files the SHA-256 digests are:

```text
8fb2554899697f57bf98435c7e080285505c2a80774ae8b0263531015944df17  python/zeleno/nrg.npz
2659ba14a04a957f8a72f052435eb934f145f6c6f62de6d71d69054c172f2888  python/zeleno/cthyb.npz
```
