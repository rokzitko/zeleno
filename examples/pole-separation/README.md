# Bath and self-energy contributions to a zero of the impurity Green's function

A pole of the self-energy and a pole of the hybridization function at the same frequency give rise to a single zero of the impurity Green's function. The residue of the inverse propagator determines only the sum of their residues.

## Auxiliary-level representation

Consider a level at zero energy with a prescribed dynamical self-energy $\Sigma(z)=s^2/z$ coupled by a hopping matrix element $V$ to a bath level at zero. Both contributions can be represented by coupling to auxiliary orbitals.

$$
G^{-1}(z)=z-\frac{s^2}{z}-\frac{V^2}{z},\qquad
G(z)=\frac{z}{z^2-s^2-V^2}.
$$

The two lines at $\pm\sqrt{s^2+V^2}$ each carry weight $1/2$. Inverting the
propagator detects a single pole. The positive weight reported by `bath_poles` is the residue of **$-G^{-1}$**, namely $s^2+V^2$. The self-energy residue $s^2$ is supplied independently in the same frequency variable. Each row of `input.dat` gives the amplitudes $s,V$, not their squares.

![The self-energy and bath levels both couple to the impurity. Their squared amplitudes add in the inverse residue.](../../docs/figures/pole-separation.png)

## Expected results

| Energy | Inverse weight | Declared self-energy weight | Bath weight |
|---:|---:|---:|---:|
| 0 | 0.09 | 0.09 | 0 |
| 0 | 0.25 | 0.09 | 0.16 |

In the first row the status is `cancelled`; the program writes a numerical zero for an absent bath pole. In the second it is `resolved`, with $V=\sqrt{0.16}=0.4$.

## Conditions for residue subtraction

Any pair $s,V$ with the same $s^2+V^2$ yields the same local spectrum. A specified self-energy residue larger than the total indicates inconsistent input data. The subtraction requires a common frequency variable and does not apply to a zero of a lattice Hilbert transform expressed in the shifted variable $z-\Sigma(z)$.
