# Thermal smoothing on a coarse grid

Run `python example.py`. The input is the normalized triangular density
$A(E)=\max(1-|E|,0)$. The grid spacing is $2.5$ times the width $\sigma=0.2$.
Compare the discrete cell sum with the integral of the linear interpolant.
In particular, the latter gives nonzero values at the original endpoints.

The exact integral is $A(x)+L(x+1)-2L(x)+L(x-1)$, where
$L(x)=\sigma\log(1+\exp(-|x|/\sigma))$. This follows by integrating the
three changes of slope against the thermal kernel. The interpolant is exact
here, even though the grid is coarse for the cell sum.
