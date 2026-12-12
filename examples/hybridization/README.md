# Hybridization of an asymmetric dimer

Run `python example.py` or [compile the C++ version](../README.md).
The local density of states on the first site has mean $-1/2$. The second site has energy $1/2$
and the hopping is $\sqrt{3}/2$. Eliminating the second site gives

$$
\Delta(z)=\frac{3/4}{z-1/2}.
$$

At $z=i\omega$ the scaled real and imaginary parts tend to $-3/8$ and $3/4$.
The weighted transforms recover both coefficients. Direct subtraction uses
$\zeta=z+1/2$ and loses precision at large $\omega$. The last line identifies the worst frequency.
