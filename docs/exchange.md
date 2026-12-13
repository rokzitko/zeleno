# Data exchange

## Identify the stored quantity before choosing a reader

The pair of numbers $(0,0.25)$ could mean a pole at zero with mass $0.25$, a density of $0.25$ per energy at zero, or a damping of $0.25$ in energy units. The corresponding terms in a dispersion integral differ. An immediate check is to ask what should happen when the spacing of the output grid is halved.

| File quantity | Contribution to a spectral integral | What is conserved? |
|---|---|---|
| Pole or histogram mass $w_j$ | $w_j F(e_j)$ | Sum of weights under rebinning |
| Smooth density $A_j$ | Integrate the interpolant times $F$ | Area under mesh refinement |
| Signed imaginary part of a diagonal retarded $G$ | Convert to $A_j=-\mathrm{Im}\thinspace G_j/\pi$ | Same area after conversion |
| Bath damping $\Gamma$ | Use $\Gamma/\pi$ for the spectrum of $\Delta$ | Integrated coupling squared |
| Complex values of $G(i\omega_n)$ | Use the Matsubara sum with $1/\beta$ | Specified frequency and moment convention |

For a uniform table of height $0.25$ from $-1$ to $1$, integrating $F=1$ gives $0.5$ for any number of knots. With spacing $0.5$, treating the five sampled heights as pole masses gives $1.25$ instead; inserting midpoints raises the spurious answer to $2.25$. Conversely, multiplying an actual pole by a bin width loses weight as the grid is refined.

## Saving an entire spectral measure

`write_spectrum(path, spectrum, metadata={"unit":"meV", "statistics":"fermion"})` writes or replaces a file. `read_spectrum(path)` returns the scalar or matrix measure; `read_spectrum(path, with_metadata=True)` returns the measure and its dictionary of string labels. Record the energy reference, units and orbital or Nambu order explicitly. The labels document the convention; they do not rescale data or change the thermal kernel. Exterior models supplied separately to completion functions are external inputs.

The portable text format is shared with C++. Include `<zeleno/spectrum_io.hpp>` and, for matrices, `<zeleno/matrix_spectrum.hpp>`. `write_spectrum` takes a path or output stream, the measure and an optional `SpectrumMetadata` map. Use `read_spectrum(path)` or `read_spectrum<MatrixSpectrum>(path)` with an optional pointer to that map as second argument. Input streams also work. See the [hard-gap round trip](../examples/hard-gap/).

The first line gives the format version, `scalar` or `matrix`, dimension, number of bands, number of poles and number of quoted metadata pairs. After the pairs, each band starts with `band`, knot count, interpolation, two powers and two active window bounds. The writer uses `zeleno-spectrum-v1` when all logarithm orders are zero. Otherwise it uses `zeleno-spectrum-v2` and appends the two integers `left_log right_log` to **every** band header. Readers accept both versions.

Each knot row gives energy followed by the real and imaginary parts of the prefactor, in row-major order for matrices. The `poles` line precedes rows with energy and integrated residues in the same layout. Decimal precision is sufficient to recover binary64 values.

In Python, `.h5` and `.hdf5` select HDF5 with the optional `h5py` dependency. The root attributes give `format`, `kind`, `dimension` and JSON `metadata`. Numbered groups under `bands` hold `energy` and `density` datasets plus interpolation, powers and window attributes. Version 2 also stores `left_log` and `right_log` attributes. `poles` holds `energy` and `weight`. Neither format samples discrete lines onto a frequency grid. A sampled Green function alone, including a TRIQS mesh, does not retain the decomposition.

## Text tables in C++

`write_gf(path, samples)` writes or replaces a text table. `read_gf(path)` returns the recorded sampled object (`SampledGF`, a variant in C++). The first line is `# zeleno-v1 real fermion 0.125`, for example. Replace `real` by `iw` or `tau` and `fermion` by `boson` as appropriate. The final field is the nonnegative imaginary offset for a retarded curve, or positive inverse temperature for thermal data. Rows contain real coordinate, real part and imaginary part. Matsubara files contain the full mesh and a real frequency column. Cancellation factors are derived diagnostics, not saved measurements. To read untagged solver columns supply the physical metadata to the appropriate constructor instead.

Include `<zeleno/table.hpp>` and use `read_table<double,double>("input.dat")` for two real columns. Iterate with `for (const auto &[energy, density] : rows)`. Specify one arithmetic type per column, for example `read_table<int,double,double>` for a twist index, energy and weight. The returned vector owns a tuple per row. Blank lines and comments from `#` to the end of a line are ignored; no header is required. Each remaining line must have exactly the declared number of finite whitespace-separated values. An unreadable or empty file is an error. A bad row reports its file and line number.

Floating-point fields accept finite representable subnormal values, including exponentially small imaginary-time endpoints. A nonzero field that underflows to zero is a conversion error.

## NRG Ljubljana

The following Python routines handle common output files. Check the operator ordering and spectral convention before comparing results. In NRG Ljubljana a request for a pair of operators conjugates the first operator.

- `read_density(path)` reads two or three columns of text: energy, real density and optionally imaginary density. It returns a `Spectrum` with a piecewise-linear continuum.
- `read_bins(path, complex_weights=False)` reads native double pairs of energy and integrated weight. For triples of energy, real weight and imaginary weight set `complex_weights=True`. These files carry no layout tag. Set the option from the calculation settings, not the file length. This reader is for ordinary native binary records on a machine with matching byte order.
- `read_nrg_h5(path)` reads version 1 HDF5 spectra. Install with `python -m pip install '.[hdf5]'` for the optional `h5py` dependency. The returned `NRGSpectrum` contains `name`, `imaginary`, `averaged_runs`, the `run` tuple $(z,\Lambda,T,\mathrm{bandrescale})$ when available, and two views of the weight described below.
- `read_tdnrg(path)` reads the six-column **text** file `tdnrg_spec_<name>.bin` as a `Quench`. The input columns are $x,|\Omega|,a_c,a_s,b_s,b_c$. With $a=a_c\cos|\Omega|t+a_s\sin|\Omega|t$ and $b=b_s\sin|\Omega|t+b_c\cos|\Omega|t$, the complex residue is $a-ib$. Two transitions with opposite frequencies reproduce both quadratures.

For HDF5 input, `ordinary` is a pole-only `Spectrum` from `/bins`. The optional `adaptive` view is an `AdaptiveRun` from `/sensitivity/bins` and `/sensitivity/elastic` for a single twist. Absent metadata or an absent adaptive view is represented by `None`. **Choose one view.** The ordinary bins may have been trimmed and already include the zero-frequency weight in the lowest positive bin. Adding the elastic weight again would count it twice.

In a broadened density file the third column is the imaginary part of the spectral density, not the imaginary part of the retarded Green function. By contrast a Matsubara table often has columns $\omega_n,\mathrm{Re}\thinspace G,\mathrm{Im}\thinspace G$. For the latter, combine the last two columns into complex values; do not use `read_density`. Check whether the solver wrote only nonnegative indices before passing values to the inverse Fourier transform.

### A sign check for a transient file

The last four TDNRG columns encode two real functions, not four independent weights. Resolving the sines and cosines into exponentials gives coefficients

$$
W_+=\frac{a_c+b_s+i(a_s-b_c)}2,\qquad
W_-=\frac{a_c-b_s-i(a_s+b_c)}2
$$

of $e^{-i|\Omega|t}$ and $e^{+i|\Omega|t}$ respectively. A row `-1 2 0.25 0 -0.25 0` selects only the second term. Its residue is $+0.25i$ at $t=\pi/4$. Swapping the sine sign leaves the weight at $t=0$ unchanged but reverses this imaginary part. Test at a nonzero time as in the [two-site quench](../examples/quench/). The [ordinary and adaptive file example](../examples/nrg-files/) separately tests the normalization of equilibrium files.

## TRIQS and HDF5

The optional `zeleno.triqs` module uses TRIQS 4 and its native `HDFArchive` reader and writer. Importing `zeleno` alone requires neither. With conda-forge, one possible installation from the project root is:

```sh
conda create -n zeleno-triqs -c conda-forge python=3.12 "triqs>=4,<5" pip
conda activate zeleno-triqs
python -m pip install .
```

`from_triqs(g)` copies a `Gf` into `Samples(mesh, data, name)` or a `BlockGf` into an ordered mapping of block names to samples. `points` returns the literal mesh coordinates. Scalar data have shape `(N,)` and matrix data `(N, rows, columns)`. Both real and complex double samples are accepted. `to_triqs(samples)` constructs a new owning object.

For scalar targets, `to_triqs` also accepts `RealFrequencyGF`, `MatsubaraGF`, `ImaginaryTimeGF` and dictionaries of these objects. Use `from_triqs(g, sampled=True)` or `read_archive(path, key, sampled=True)` to recover thermal objects with their statistics and inverse temperature. Supply a full frequency grid or a uniform imaginary-time grid. The Bose zero counts once in TRIQS's nonnegative half. A real TRIQS mesh has no statistics or imaginary offset: supply both explicitly, for example `from_triqs(g, sampled=True, statistics=z.Statistics.fermion, eta=0.1)`. To preserve a matrix target, exact mesh type or object name, keep the default `Samples` mode.

For a mixed `BlockGf`, common `statistics` and `eta` apply only to real-frequency blocks. If they differ, pass `real_metadata={"impurity": (z.Statistics.fermion, 0.001), "response": (z.Statistics.boson, 0.005)}` instead. In both `from_triqs` and `read_archive` this mapping must cover exactly the real-frequency blocks. Thermal blocks always use their native metadata.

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

The mesh preserves its native thermal information. A real-frequency table by itself cannot specify the chemical potential, the meaning of the operator pair or the Nambu spinor. Record these independently. Separate pole lists and assumptions about missing tails cannot be recovered from samples alone.

For the [nonuniform archive](../examples/triqs/), the fourth mesh point is $0.2$ and its sample $4-2i$. A round trip should reproduce both the points and complex data with zero maximum difference. Checking only the length, endpoints and data array would miss relabeling these samples with a uniform grid. For a `BlockGf` check the ordered block names and the orbital dimension of each block as well. Two identical spin blocks are two copies of a per-spin observable, not a spin-summed spectral density.
