# Does a zero of the impurity propagator require a bath level?

An interaction-induced zero and a zero induced by hybridization can look identical in a measured $G$. The two cases below differ by one bath orbital. Can its residue be inferred without counting the interaction twice?

## What is actually measured?

Run `python example.py` or compile `example.cpp`. Consider an impurity at zero
energy with a specified dynamical self-energy $\Sigma(z)=s^2/z$ and a bath
level at zero with hopping $V$. Both terms can be represented by coupling to
auxiliary orbitals. This is a prescribed self-energy model.

$$
G^{-1}(z)=z-\frac{s^2}{z}-\frac{V^2}{z},\qquad
G(z)=\frac{z}{z^2-s^2-V^2}.
$$

The two lines at $\pm\sqrt{s^2+V^2}$ each carry weight $1/2$. Inverting the
propagator detects a single pole. The positive weight reported by `bath_poles` is the residue of **$-G^{-1}$**, namely $s^2+V^2$. The self-energy residue $s^2$ is supplied independently in the same frequency variable. Each row of `input.dat` gives the amplitudes $s,V$, not their squares.

## Expected results

| Energy | Inverse weight | Declared self-energy weight | Bath weight |
|---:|---:|---:|---:|
| 0 | 0.09 | 0.09 | 0 |
| 0 | 0.25 | 0.09 | 0.16 |

In the first row the status is `cancelled`; the program writes a numerical zero for an absent bath pole. In the second it is `resolved`, with $V=\sqrt{0.16}=0.4$.

## When subtraction is justified

The local spectrum fixes only the sum of the two squared amplitudes. Replacing $s,V$ by a different pair of the same length leaves it unchanged. An overlarge declared self-energy weight would be evidence of incompatible inputs, not a negative bath level. Do not apply this subtraction to a lattice DOS zero expressed in the shifted variable $z-\Sigma(z)$.
