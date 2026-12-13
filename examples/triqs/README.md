# Exchange of a nonuniform frequency mesh with TRIQS

A real-frequency mesh is often denser near the chemical potential. Replacing it by a uniform mesh with the same endpoints would assign the calculated Green's function to different energies. This example preserves both the frequency coordinates and the spin and orbital structure in a TRIQS archive.

## One pole, two equivalent spin blocks

The Python example requires TRIQS 4. The file `input.dat` lists five real frequencies. For either spin an isolated level at zero energy with unit residue is evaluated a fixed distance $\eta=0.1$ above the real axis:

$$
G(\omega+i\eta)=\frac{\omega-i\eta}{\omega^2+\eta^2},\qquad
A_\eta(\omega)=\frac{\eta}{\pi(\omega^2+\eta^2)}.
$$

`MeshReFreqPts` stores the real coordinates. For the scalar `RealFrequencyGF`, the statistics and imaginary offset must be supplied on conversion back with `sampled=True`. With explicit orbital indices the data have shape `(5,1,1)`, one orbital matrix per frequency. `to_triqs` converts a mapping of the two spins to a `BlockGf`; `from_triqs` copies the blocks back. The spin-up block is stored as a native `Gf` under the key `G` in a temporary HDF5 archive.

![Assigning the five samples to equally spaced frequencies displaces the resonance. The dashed curve is the exact propagator at the original offset.](../../docs/figures/triqs.png)

## Expected results

The program checks all mesh coordinates on reading and reports:

| Points | Largest absolute change | Imaginary part at zero |
|---:|---:|---:|
| 5 | 0 | -10 |

For another check, at the fourth point $\omega=0.2$ the complex sample is $4-2i$. On an evenly spaced five-point mesh between $-1$ and $2$ the fourth energy would instead be $1.25$.

## Interpretation of archived data

The peak height is set by the chosen $\eta$ and does not measure an intrinsic decay rate. The archived samples alone specify neither the offset nor the underlying pole spectrum or a unique interpolant. These quantities require separate documentation. For permanent storage, `write_archive` accepts a path outside the temporary directory and refuses to overwrite an existing file.
