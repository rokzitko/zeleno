# A zero-energy bath pole between two bands

Run `python example.py` or [compile the C++ version](../README.md).
The normalized DOS is $A(E)=|E|-1$ on $1<|E|<2$ and zero elsewhere.
By symmetry $G(0)=0$. The residue of the bath pole is

$$
R=\left[2\int_1^2\frac{E-1}{E^2}\thinspace dE\right]^{-1}
=\frac{1}{2\log 2-1}.
$$

The coefficient of $1/z$ in $\Delta(z)$ is the band variance $17/6$.
Subtracting $R$ leaves the integrated continuous weight of the bath.
The gap is present in the input DOS; the pole belongs to the hybridization.
