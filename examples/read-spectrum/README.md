# Does the spectral file describe one orbital?

`input.dat` gives energy and spectral density per spin, in units of a common energy and its inverse. Each pair of rows defines a straight segment. The triangle has height $2/3$, base 3 and centroid at $(-1+0+2)/3$. Thus the canonical sum rule and first moment are

$$
M_0=\int A(E)\thinspace dE=1,\qquad M_1=\int E A(E)\thinspace dE=1/3.
$$

The programs test both moments and the sign of the density before computing $n(T)=\int A(E)f(E,T)\thinspace dE$. The columns are temperature, occupation, mass and first moment. At zero temperature only the left triangle contributes: $n=1/3$. At $T=1/8$ the result is 0.33761352. There is more weight just above the chemical potential than just below it, so heating increases the occupation. `reference.py` integrates the two sides independently with mpmath.

![Thermal occupation of the asymmetric band](../../docs/figures/read-spectrum.png)

Try halving the peak. The mass check fails. Before rescaling a solver file, check the frequency cutoff, omitted poles, spin convention and whether the second column is actually the signed imaginary part. Summing the three ordinates as discrete masses would give $2/3$.
