# Measuring occupation at the two ends of imaginary time

For the same flat band from $-1$ to $2$, compare two temperatures on a common fractional mesh $u=\tau/\beta$. A fermion propagating for positive imaginary time has

$$
G(\tau)=-\int A(E)\frac{e^{-\tau E}}{1+e^{-\beta E}}\thinspace dE .
$$

Read $u$, then $G$ at $\beta=4$ and $16$. The occupied weight is $-G(\beta^-)$, approaching $1/3$ on cooling. The empty weight is $-G(0^+)$. Their sum must be one. The programs compare the last sample with a separate Fermi integral; the reference uses 128-point Gauss–Legendre quadrature.

![Thermal curves at the same fractional time](../../docs/figures/density-tau.png)

The midpoint probes a shrinking thermal interval around zero; here $-\beta G(\beta/2)/\pi$ tends to $1/3$ in inverse energy units. Do not force the last point to be minus the first: the endpoints are on opposite sides of the discontinuity after antiperiodic extension.
