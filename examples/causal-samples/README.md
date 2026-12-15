# Two samples with negative imaginary parts

Assume $G(i)=-i/2$ and $G(3i)=iy$ with $y<0$. A positive measure requires the following matrix to be positive semidefinite:

$$
P=\begin{pmatrix}1/2&(1/2-y)/4\\
(1/2-y)/4&-y/3\end{pmatrix}.
$$

Its smaller eigenvalue is $(\mathrm{tr}\thinspace P-\sqrt{(\mathrm{tr}\thinspace P)^2-4\det P})/2$. For $y=-0.1$ the determinant is $-7/1200$. Each sample separately has the causal sign, but they cannot both be exact. Allowing an absolute error of $0.03$ at each point makes the eigenvalue test inconclusive.

As an independent reference, two lines of equal weight at $\pm1$ give $G(z)=z/(z^2-1)$. Check $G^R(0)=0$ along with both imaginary-axis samples. The second row passes the Pick test but disagrees with this particular reference. The moments $(1,0,1)$ saturate $M_2\le D^2 M_0$ for support $[-D,D]$ at $D=1$ and violate it for $D=0.9$.

The columns are $y$, the smaller eigenvalue, $|y+0.3|$, and indicators for a failed or inconclusive Pick test. The second input column is a deterministic error bound, not a standard deviation.

![The shaded region violates Pick positivity for exact data. Only one sample pair agrees with the specified two-line spectrum.](../../docs/figures/causal-samples.png)
