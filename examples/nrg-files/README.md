# Counting elastic weight once in NRG files

An NRG archive may contain a conventional pole histogram and an adaptive representation of the same transitions. Is the elastic peak extra weight? Test the accounting with a synthetic one-twist spectrum small enough to sum by hand. No solver files are needed.

## Reproduce both layouts

Install the `hdf5` extra and run `python example.py`. Each row gives energy, integrated weight and logarithmic sensitivity; the last column is unused at zero. The Python program writes two temporary files:

- The native binary file has two doubles per line, energy then weight. `read_bins` returns a pure pole spectrum. There is no header or sensitivity column.
- The version-1 HDF5 file contains the same ordinary `/bins`, plus nonzero lines in `/sensitivity/bins` in the order **energy, sensitivity, weight**. The adaptive view stores $W_0$ in `/sensitivity/elastic`. The run tuple is $(z,\Lambda,T,\mathrm{bandrescale})=(1,2,0.1,1)$.

The input represents the positive measure

$$
A(E)=\tfrac12\delta(E+1)+\tfrac14\delta(E)+\tfrac14\delta(E-1).
$$

`read_nrg_h5` returns both views. The ordinary mass is the sum of all weights; the adaptive mass is the sum over inelastic lines **plus** $W_0$. Here the ordinary zero mode is exactly at zero. In solver output it can instead be assigned to a small positive bin.

The standalone C++ version constructs both views in memory and writes only the native records. It reports the mass written, the two in-memory masses and the same first moment and streamed density as Python. It needs no HDF5 library.

## Expected results

| Binary mass | Ordinary mass | Adaptive mass | First moment | Smoothed density at zero |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | -0.25 | 1.41047396 |

`nrg_broaden_file` processes one record per chunk to exercise the chunk boundaries. Its result agrees with in-memory broadening of the ordinary HDF5 poles. The chosen **peak** crossover has $\alpha=0.4$, $\omega_0=0.1$. Both outer lines are purely logarithmic, so only the zero mode contributes at the origin:

$$
A_{\rm smooth}(0)=\frac{W_0}{\omega_0\sqrt\pi}=\frac{2.5}{\sqrt\pi}.
$$

## A diagnostic before broadening

Adding the adaptive elastic mass to the ordinary histogram would yield 1.25, yet leave the first moment unchanged. Checking the first moment alone would miss this error. On real data compare the two masses before smoothing and check the trimming and averaging conventions before interpreting any difference. For large files increase `chunk_size`; it changes buffering, not the physical width.
