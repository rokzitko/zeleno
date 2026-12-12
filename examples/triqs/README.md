# Write a TRIQS Green function

A solver has computed a retarded Green function on a mesh concentrated near the chemical potential. Replacing that mesh by a uniform one with the same endpoints silently changes which energies the samples represent. How can the actual mesh and orbital structure be passed to TRIQS?

## One pole, two equivalent spin blocks

With TRIQS 4 installed, run `python example.py`. `input.dat` lists the five real probe frequencies. For either spin an isolated zero level with unit residue is evaluated a fixed distance $\eta=0.1$ above the real axis:

$$
G(\omega+i\eta)=\frac{\omega-i\eta}{\omega^2+\eta^2},\qquad
A_\eta(\omega)=\frac{\eta}{\pi(\omega^2+\eta^2)}.
$$

`MeshReFreqPts` stores the real coordinates, not the imaginary displacement. First exchange the scalar `RealFrequencyGF`, supplying the known statistics and offset on return with `sampled=True`. Then keep the orbital axes explicitly: the array has shape `(5,1,1)`, one orbital matrix per frequency. `to_triqs` converts a mapping of the two spins to a `BlockGf`; `from_triqs` copies the blocks back. Write just the up block as a native `Gf` under key `G` in a temporary HDF5 archive.

## Expected results

The program checks all mesh coordinates on reading and reports:

| Points | Largest absolute change | Imaginary part at zero |
|---:|---:|---:|
| 5 | 0 | -10 |

For another check, at the fourth point $\omega=0.2$ the complex sample is $4-2i$. On an evenly spaced five-point mesh between $-1$ and $2$ the fourth energy would instead be $1.25$.

## What survives exchange?

The peak height is set by the chosen $\eta$, not an intrinsic decay rate. The archived samples do not specify that choice, the original pole list or a unique continuation between knots. Record those assumptions along with the data. To retain the archive choose a new permanent path outside the temporary directory; `write_archive` refuses to overwrite an existing file.
