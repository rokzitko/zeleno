# Elastic spectral weight in NRG files

An NRG archive may contain both a conventional pole histogram and an adaptive representation of the same transitions. The elastic weight belongs to both representations and must be counted only once. A synthetic spectrum for a single twist illustrates the two conventions without requiring solver output.

## Binary and HDF5 representations

The Python example requires the `hdf5` extra. Each input row specifies energy, integrated weight and logarithmic sensitivity; the last column is unused at zero. The program writes two temporary files:

- The native binary file has two doubles per record, energy followed by weight. `read_bins` returns a purely discrete spectrum. There is no header or sensitivity column.
- The version-1 HDF5 file contains the same ordinary `/bins`, plus nonzero lines in `/sensitivity/bins` in the order **energy, sensitivity, weight**. The adaptive view stores $W_0$ in `/sensitivity/elastic`. The run tuple is $(z,\Lambda,T,\mathrm{bandrescale})=(1,2,0.1,1)$.

The input represents the positive measure

$$
A(E)=\tfrac12\delta(E+1)+\tfrac14\delta(E)+\tfrac14\delta(E-1).
$$

`read_nrg_h5` returns both representations. In the ordinary histogram the zeroth moment is the sum of all bin weights. In the adaptive representation it is the sum over inelastic lines plus $W_0$. Here the elastic contribution lies at zero in both representations. In solver output it may be included in the lowest positive bin of the ordinary histogram.

The C++ program constructs both representations in memory and writes only the native records. It reports the integrated weight in the file and in both representations, followed by the same first moment and broadened density as the Python program. It requires no HDF5 library.

![Ordinary histogram and the three broadened contributions. The elastic weight at zero gives the central Gaussian.](../../docs/figures/nrg-files.png)

## Expected results

| Binary $M_0$ | Ordinary $M_0$ | Adaptive $M_0$ | First moment | Broadened density at zero |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | -0.25 | 1.41047396 |

`nrg_broaden_file` reads one record at a time in this calculation. Its result agrees with broadening the ordinary HDF5 spectrum in memory. For the peak-based crossover with $\alpha=0.4$ and $\omega_0=0.1$, both outer lines are broadened with purely logarithmic kernels. Only the zero mode contributes at the origin:

$$
A_{\rm smooth}(0)=\frac{W_0}{\omega_0\sqrt\pi}=\frac{2.5}{\sqrt\pi}.
$$

## Zeroth and first moments

Adding the adaptive elastic weight to the ordinary histogram would give $M_0=1.25$ without changing $M_1$. The first moment alone is therefore insensitive to double counting at zero energy. A comparison of the two zeroth moments requires identical trimming and averaging conventions before broadening. For large files `chunk_size` controls the number of records processed together and has no effect on the physical linewidth.
