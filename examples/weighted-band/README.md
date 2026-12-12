# Energy weighting without catastrophic cancellation

Run `python example.py` or [compile the C++ version](../README.md).
The Steffen interpolant through these three points is $A(E)=1-2E^2+|E|^3$ for $|E|\le 1$.
It has $M_0=7/6$, $M_1=0$ and $M_2=1/5$. The weight differs from the area of the linear triangle.

The identity $H_1(z)=zG(z)-M_0$ subtracts nearly equal numbers. At $z=10^{14}$
the difference is only $2\times10^{-29}$. Instead use `s.weighted(z, 1)`.
The last entry in the first output row is $z^2 H_1(z)$, which tends to $M_2$.

The second row checks $\mathrm{Im}\thinspace G(i)=3+\log 2-3\pi/2$ and an eight-term expansion at $5i$.
For even $k$, $M_k=2[1/(k+1)-2/(k+3)+1/(k+4)]$; the odd moments vanish.
The final number bounds the absolute series truncation error for this interpolant.
