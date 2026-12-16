# Data exchange

## Physical interpretation of tabulated data

The numerical pair $(0,0.25)$ may specify a pole of residue $0.25$ at zero energy, a spectral density of $0.25$ per unit energy at the Fermi level or a damping of $0.25$ in energy units. The dimensions of the second column determine how it enters a spectral integral. In particular, a discrete residue is independent of the mesh spacing.

| Tabulated quantity | Contribution to an integral or sum | Normalization or convention |
|---|---|---|
| Pole residue or integrated bin weight $w_j$ | $w_j F(e_j)$ | Sum of weights under rebinning |
| Smooth density $A_j$ | Integral of the interpolant times $F$ | Area under mesh refinement |
| Signed imaginary part of a diagonal retarded $G$ | $A_j=-\mathrm{Im}\thinspace G_j/\pi$ | Same area after conversion |
| Bath damping $\Gamma$ | Spectral density $\Gamma/\pi$ of $\Delta$ | Integrated coupling squared |
| Complex values of $G(i\omega_n)$ | Matsubara sum with $1/\beta$ | Specified frequency and moment convention |

For a constant density of $0.25$ on $[-1,1]$ the integral with $F=1$ is $0.5$ for any number of knots. At a spacing of $0.5$, interpreting the five sampled values as pole residues would give $1.25$ instead. Halving the spacing would increase the sum to $2.25$. Conversely, multiplying discrete residues by the bin width would give a vanishing total weight in the limit of a fine mesh.

## Checking conventions before arithmetic

The optional `Conventions` class in `<zeleno/conventions.hpp>` describes a calculation with string labels. For example, two fermionic tables on the same mesh can use different Hartree conventions. Subtracting a static term twice then shifts a resonance by $Un$ even though every mesh check passes.

```python
import numpy as np
import zeleno as z

iw = z.matsubara_grid(16,8,full=True)
c = z.Conventions(dict(unit="eV",mu="0",temperature="0.125",
                       spin="per_spin",hartree="included",basis="d"))
g0 = z.MatsubaraGF(iw.imag,1/(iw+1),8,conventions=c)
s = z.MatsubaraGF(iw.imag,1+1/iw,8,conventions=c)
g = g0.dyson(s)
np.testing.assert_allclose(g.values,iw/(iw**2-1))
c.require_compatible(g.to_tau([0,4,8],[1,0,1]).conventions)
```

`RealFrequencyGF`, `MatsubaraGF` and `ImaginaryTimeGF` accept `conventions` as their last argument. Addition, subtraction and the sampled Dyson and self-energy operations require equal label sets and equal values, including the distinction between absent and present. An annotated table cannot be combined silently with an unannotated one. Inversion, arithmetic and thermal transforms carry the common conventions forward. Labels describe the shared calculation, not the physical dimension of each intermediate result.

| Key | Accepted values and meaning |
|---|---|
| `unit` | Energy unit, e.g., `eV` or `meV` |
| `mu`, `temperature` | Chemical potential in the original energy frame and nonnegative temperature in that unit |
| `physical_width`, `artificial_width` | Nonnegative widths in energy units; use `broadening` to name the kernel and width convention |
| `operators`, `basis`, `nambu` | Ordered operator pair, orbital basis, spinor order and phase convention |
| `statistics` | `fermion` or `boson`, consistent with the mesh |
| `spin` | `per_spin` or `summed` |
| `hartree` | `included` in $\Sigma$ or `absorbed` into the level |
| `quantity` | `complex`, `density`, `imaginary`, `residue` or `damping` |
| `frequency` | `angular` or `cyclic` |

All keys are optional. The energy labels are parsed as finite binary64 numbers and stored in round-trip decimal form; `-0` and `0.0` agree. Text such as `basis` is compared literally. Thermal samples require $T\beta=1$ to rounding precision if `temperature` is present. Sampled Green's functions require `complex` and `angular` when specified. The imaginary evaluation offset `eta` belongs to the mesh and is checked separately from a width applied to the data. There is no implicit basis rotation, conversion of units, factor of $\pi$ or spin sum. Extracting bare arrays or a `Spectrum` from a table leaves these checks to the caller.

## Storage of a spectral measure

`write_spectrum(path, spectrum, metadata={"unit":"meV", "statistics":"fermion"})` writes or replaces a file. `read_spectrum(path)` returns the scalar or matrix measure; `read_spectrum(path, with_metadata=True)` also returns a dictionary of string labels. The energy origin, units and orbital or Nambu ordering can be recorded in these labels. They document the conventions without rescaling the data or selecting a thermal kernel. A model for the high-energy tails supplied to a completion routine is a separate input.

The portable text format is common to C++ and Python. The C++ headers are `<zeleno/spectrum_io.hpp>` and, for matrices, `<zeleno/matrix_spectrum.hpp>`. `write_spectrum` accepts a path or output stream, the measure and an optional `SpectrumMetadata` map. Both `read_spectrum(path)` and `read_spectrum<MatrixSpectrum>(path)` accept an optional pointer to that map as the second argument. An input stream can replace the path. The [two-band semiconductor](../examples/hard-gap/) illustrates storage and retrieval without loss of spectral information.

For a checked exchange use `write_spectrum(path,s,metadata=c)` followed by `read_spectrum(path,expected=c)` with a `Conventions` instance. This validates all labels on input. In C++ write `c.labels()` and check the returned map with `c.require_compatible(zeleno::Conventions(labels))`. Free-form dictionaries remain available for other metadata without this check; `with_metadata=True` always returns the labels as a dictionary alongside the measure. Spectra do not carry the file metadata into their algebra.

The first line gives the format version, `scalar` or `matrix`, dimension, number of bands, number of poles and number of quoted metadata pairs. After the pairs, each band starts with `band`, knot count, interpolation, two powers and two active window bounds. The writer uses `zeleno-spectrum-v1` when all logarithm orders are zero. Otherwise it uses `zeleno-spectrum-v2` and appends the two integers `left_log right_log` to **every** band header. Readers accept both versions.

Each knot row gives energy followed by the real and imaginary parts of the prefactor, in row-major order for matrices. The `poles` line precedes rows with energy and integrated residues in the same layout. Decimal precision is sufficient to recover binary64 values.

Logarithm orders are signed integers. The special order `-2` paired with power `-1` denotes the marginal factor $1/\lbrace d[1+\log(W/d)]^2\rbrace$ at distance $d$ from one edge. Both parameters at the other edge must be zero. Preserve the full knot range when exchanging an active subinterval: it sets the scale $W$ even if most of the band lies outside the window.

In Python, `.h5` and `.hdf5` select HDF5 with the optional `h5py` dependency. The root attributes give `format`, `kind`, `dimension` and JSON `metadata`. Numbered groups under `bands` hold `energy` and `density` datasets plus interpolation, powers and window attributes. Version 2 also stores `left_log` and `right_log` attributes. `poles` holds `energy` and `weight`. Neither format samples discrete lines onto a frequency grid. A sampled Green's function alone, including a TRIQS mesh, does not retain the decomposition.

## Sampled text tables

`write_gf(path, samples)` writes or replaces a text table. `read_gf(path)` returns the recorded sampled object (`SampledGF`, a variant in C++). In the header `# zeleno-v1 real fermion 0.125` the domain is `real`, `iw` or `tau` and the statistics are `fermion` or `boson`. The final field is the nonnegative imaginary offset for a retarded curve or the positive inverse temperature for thermal data. Each row gives the real coordinate followed by the real and imaginary parts of the sample. Matsubara files contain the full mesh and a real frequency column. Cancellation factors and the origin of reflected samples are not stored. For untagged solver data the missing physical information must be supplied to the appropriate constructor.

Empty labels select `zeleno-v1`. Otherwise `zeleno-v2` appends the number of labels and pairs of quoted strings to the first line. Quotes and backslashes inside strings are backslash escaped. Missing, duplicate or unrecognized keys are errors. For example:

```text
# zeleno-v2 iw fermion 8 3 "hartree" "absorbed" "spin" "per_spin" "unit" "eV"
```

The [thermal round trip](../examples/sampled/) illustrates this choice of energy origin.

The header `<zeleno/table.hpp>` provides `read_table<double,double>("input.dat")` for two real columns. Each template argument specifies the arithmetic type of one column, e.g., `read_table<int,double,double>` for a twist index, energy and weight. The returned vector contains one tuple per row, accessible as in `for (const auto &[energy, density] : rows)`. Blank lines and comments from `#` to the end of a line are ignored; no header is required. Each remaining line must have exactly the declared number of finite whitespace-separated values. An unreadable or empty file is an error. A malformed row is reported with the filename and line number.

Floating-point fields accept finite representable subnormal values, including exponentially small imaginary-time endpoints. A nonzero field that underflows to zero is a conversion error.

## NRG Ljubljana

The Python routines below read several types of solver output. In NRG Ljubljana the first operator in a requested pair is conjugated. This convention fixes the order of the indices in comparisons of off-diagonal correlators.

- `read_density(path)` reads two or three columns of text: energy, real density and optionally imaginary density. It returns a `Spectrum` with a piecewise-linear continuum.
- `read_bins(path, complex_weights=False)` reads pairs of native doubles giving the energy and integrated weight. With `complex_weights=True` each record contains three doubles: the energy and the real and imaginary parts of the weight. The byte order must match that of the writing machine. The files have no layout tag, and their length alone does not distinguish the two conventions.
- `read_nrg_h5(path)` reads version 1 HDF5 spectra. Install with `python -m pip install '.[hdf5]'` for the optional `h5py` dependency. The returned `NRGSpectrum` contains `name`, `imaginary`, `averaged_runs`, the `run` tuple $(z,\Lambda,T,\mathrm{bandrescale})$ when available, and two views of the weight described below.
- `read_tdnrg(path)` reads the six-column **text** file `tdnrg_spec_<name>.bin` as a `Quench`. The input columns are $x,|\Omega|,a_c,a_s,b_s,b_c$. With $a=a_c\cos|\Omega|t+a_s\sin|\Omega|t$ and $b=b_s\sin|\Omega|t+b_c\cos|\Omega|t$, the complex residue is $a-ib$. Two transitions with opposite frequencies reproduce both quadratures.

For HDF5 input, `ordinary` is a pole-only `Spectrum` from `/bins`. The optional `adaptive` representation is an `AdaptiveRun` from `/sensitivity/bins` and `/sensitivity/elastic` for a single twist. Absent metadata or an absent adaptive representation is indicated by `None`. These are alternative descriptions of the same transitions. The ordinary bins may have been trimmed and may already include the zero-frequency weight in the lowest positive bin. Adding the elastic weight again would count it twice.

In a broadened density file the third column is the imaginary part of the spectral density. In a Matsubara table with columns $\omega_n,\mathrm{Re}\thinspace G,\mathrm{Im}\thinspace G$ it is the imaginary part of the Green's function itself. The latter two columns form a single complex sample and are inappropriate input for `read_density`. The inverse Fourier transform also requires the frequency layout, in particular whether the file contains only nonnegative indices.

On these headerless inputs `read_density` and `read_bins` accept `conventions=c` to check a declared `quantity` against `density` or `residue`, respectively, and reject cyclic frequencies. Supply the labels from the solver's description of the output. The numbers alone cannot distinguish a density from a damping.

### Phase convention for TDNRG transitions

The last four TDNRG columns encode two real functions, not four independent weights. Resolving the sines and cosines into exponentials gives coefficients

$$
W_+=\frac{a_c+b_s+i(a_s-b_c)}2,\qquad
W_-=\frac{a_c-b_s-i(a_s+b_c)}2
$$

of $e^{-i|\Omega|t}$ and $e^{+i|\Omega|t}$, respectively. The row `-1 2 0.25 0 -0.25 0` selects only the second term. Its residue is $+0.25i$ at $t=\pi/4$. Reversing the sign of the sine term changes this imaginary part without changing the weight at $t=0$. The [two-site quench](../examples/quench/) tests this convention at nonzero time. The [ordinary and adaptive file example](../examples/nrg-files/) tests the normalization of equilibrium data.

## TRIQS and HDF5

The optional `zeleno.triqs` module uses TRIQS 4 and its native `HDFArchive` reader and writer. Importing `zeleno` alone requires neither. With conda-forge, one possible installation from the project root is:

```sh
conda create -n zeleno-triqs -c conda-forge python=3.12 "triqs>=4,<5" pip
conda activate zeleno-triqs
python -m pip install .
```

`from_triqs(g)` copies a `Gf` into `Samples(mesh, data, name)` or a `BlockGf` into an ordered mapping of block names to samples. `points` returns the literal mesh coordinates. Scalar data have shape `(N,)` and matrix data `(N, rows, columns)`. Both real and complex double samples are accepted. `to_triqs(samples)` constructs a new owning object.

For scalar targets, `to_triqs` also accepts `RealFrequencyGF`, `MatsubaraGF`, `ImaginaryTimeGF` and dictionaries of these objects. The reverse conversion with `from_triqs(g, sampled=True)` or `read_archive(path, key, sampled=True)` preserves the statistics and inverse temperature of thermal data. It requires a full frequency grid or a uniform imaginary-time grid. The bosonic zero mode occurs once in the nonnegative half of the TRIQS mesh. A real-frequency mesh carries neither statistics nor an imaginary offset. Both must be specified separately, e.g., `from_triqs(g, sampled=True, statistics=z.Statistics.fermion, eta=0.1)`. The default `Samples` representation preserves matrix targets, the original mesh type and the object name.

For a mixed `BlockGf`, common `statistics` and `eta` apply only to real-frequency blocks. Block-dependent values can be specified by `real_metadata={"impurity": (z.Statistics.fermion, 0.001), "response": (z.Statistics.boson, 0.005)}`. In both `from_triqs` and `read_archive` this mapping must cover exactly the real-frequency blocks. Thermal blocks always use their native metadata.

```python
from tempfile import TemporaryDirectory
import numpy as np
from triqs.gfs import MeshReFreqPts
from zeleno.triqs import Samples, write_archive, read_archive

w = np.array([-1., -0.01, 0., 0.2, 2.])
g = 1/(w+0.1j)
s = Samples(MeshReFreqPts(w), g[:, None, None])
with TemporaryDirectory() as tmp:
    path = f"{tmp}/example.h5"
    write_archive(path, "G", s)
    restored = read_archive(path, "G")
np.testing.assert_array_equal(restored.points, w)
np.testing.assert_array_equal(restored.data, s.data)
```

`write_archive` creates a new file and refuses to replace an existing path. `read_archive` expects the selected key to contain a native `Gf` or `BlockGf`. Supported meshes are `MeshReFreq`, `MeshReFreqPts`, `MeshReFreqLog`, `MeshImTime` and `MeshImFreq`. No interpolation, analytic continuation or spin summation is performed.

The mesh preserves its native thermal information. `from_triqs` accepts `conventions` for a single object or a mapping keyed by every block name. For an annotated object `write_archive` stores a companion JSON string at `key+"__zeleno_v1"`; `read_archive` restores these labels on `Samples` or on the scalar sampled objects. The native `Gf` returned by `to_triqs` alone carries no such record. Keep the companion with its original data; real-mesh statistics and `eta` are still required for sampled import. Neither path reconstructs the original pole decomposition or unmeasured tails.

![Original frequency coordinates and the spurious displacement of the resonance if the same samples are assigned to a uniform mesh.](figures/triqs.png)

In the [nonuniform archive](../examples/triqs/) the fourth mesh point is $0.2$ and its value is $4-2i$. Both the coordinates and the complex values are reproduced exactly. Comparison of the length, endpoints and data array alone would miss a reassignment of the data to a uniform mesh. For a `BlockGf` the order of the block names and the orbital dimension of each block are also significant. Two identical spin blocks represent two copies of a per-spin observable, rather than a spin sum.
