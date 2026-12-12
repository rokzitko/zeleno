# Data exchange

## NRG Ljubljana

The following Python routines handle common output files. Check the operator ordering and spectral convention before comparing results. In NRG Ljubljana a request for a pair of operators conjugates the first operator.

- `read_density(path)` reads two or three columns of text: energy, real density and optionally imaginary density. It returns a `Spectrum` with a piecewise-linear continuum.
- `read_bins(path, complex_weights=False)` reads native double pairs of energy and integrated weight. For triples of energy, real weight and imaginary weight set `complex_weights=True`. These files carry no layout tag. Set the option from the calculation settings, not the file length. This reader is for ordinary native binary records on a machine with matching byte order.
- `read_nrg_h5(path)` reads version 1 HDF5 spectra. Install with `python -m pip install '.[hdf5]'` for the optional `h5py` dependency. The returned `NRGSpectrum` contains `name`, `imaginary`, `averaged_runs`, the `run` tuple $(z,\Lambda,T,\mathrm{bandrescale})$ when available, and two views of the weight described below.
- `read_tdnrg(path)` reads the six-column **text** file `tdnrg_spec_<name>.bin` as a `Quench`. The input columns are $x,|\Omega|,a_c,a_s,b_s,b_c$. With $a=a_c\cos|\Omega|t+a_s\sin|\Omega|t$ and $b=b_s\sin|\Omega|t+b_c\cos|\Omega|t$, the complex residue is $a-ib$. Two transitions with opposite frequencies reproduce both quadratures.

For HDF5 input, `ordinary` is a pole-only `Spectrum` from `/bins`. The optional `adaptive` view is an `AdaptiveRun` from `/sensitivity/bins` and `/sensitivity/elastic` for a single twist. Absent metadata or an absent adaptive view is represented by `None`. **Choose one view.** The ordinary bins may have been trimmed and already include the zero-frequency weight in the lowest positive bin. Adding the elastic weight again would count it twice.

In a broadened density file the third column is the imaginary part of the spectral density, not the imaginary part of the retarded Green function. By contrast a Matsubara table often has columns $\omega_n,\mathrm{Re}\thinspace G,\mathrm{Im}\thinspace G$. For the latter, combine the last two columns into complex values; do not use `read_density`. Check whether the solver wrote only nonnegative indices before passing values to the inverse Fourier transform.

## TRIQS and HDF5

The optional `zeleno.triqs` module uses TRIQS 4 and its native `HDFArchive` reader and writer. Importing `zeleno` alone requires neither. With conda-forge, one possible installation from the project root is:

```sh
conda create -n zeleno-triqs -c conda-forge python=3.12 "triqs>=4,<5" pip
conda activate zeleno-triqs
python -m pip install .
```

`from_triqs(g)` copies a `Gf` into `Samples(mesh, data, name)` or a `BlockGf` into an ordered mapping of block names to samples. `points` returns the literal mesh coordinates. Scalar data have shape `(N,)` and matrix data `(N, rows, columns)`. Both real and complex double samples are accepted. `to_triqs(samples)` constructs a new owning object.

```python
import numpy as np
from triqs.gfs import MeshReFreqPts
from zeleno.triqs import Samples, write_archive, read_archive

w = np.array([-1., -0.01, 0., 0.2, 2.])
g = 1/(w+0.1j)
s = Samples(MeshReFreqPts(w), g[:, None, None])
write_archive("example.h5", "G", s)
restored = read_archive("example.h5", "G")
np.testing.assert_array_equal(restored.data, s.data)
```

`write_archive` creates a new file and refuses to replace an existing path. `read_archive` expects the selected key to contain a native `Gf` or `BlockGf`. Supported meshes are `MeshReFreq`, `MeshReFreqPts`, `MeshReFreqLog`, `MeshImTime` and `MeshImFreq`. No interpolation, analytic continuation or spin summation is performed.

The mesh preserves its native thermal information. A real-frequency table by itself cannot specify the chemical potential, the meaning of the operator pair or the Nambu spinor. Record these independently. Separate pole lists and assumptions about missing tails cannot be recovered from samples alone.
