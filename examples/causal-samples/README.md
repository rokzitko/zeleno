# Two samples with negative imaginary parts

Assume $G(i)=-i/2$ and $G(3i)=iy$ with $y<0$. A positive measure requires the following matrix to be positive semidefinite:

$$
P=\begin{pmatrix}1/2&(1/2-y)/4\\
(1/2-y)/4&-y/3\end{pmatrix}.
$$

Its smaller eigenvalue is $(\mathrm{tr}\thinspace P-\sqrt{(\mathrm{tr}\thinspace P)^2-4\det P})/2$. For $y=-0.1$ the determinant is $-7/1200$. Each sample separately has the causal sign, but they cannot both be exact. Allowing an absolute error of $0.03$ at each point makes the eigenvalue test inconclusive.

For the same errors, `pick_witness` tests just the direction of the minimum eigenvector. At $y=-0.1$ this is proportional to $(9,-14-\sqrt{277})$. After normalization the quadratic form is $-0.010722$ and can increase by at most 0.006824. It therefore stays negative even if both samples change.

The [vertical-line test](../../docs/diagnostics.md#dense-samples-on-a-vertical-line) `check_stieltjes` resolves this case even with those errors. The product $-\eta\thinspace\mathrm{Im}\thinspace G(i\eta)$ must be nondecreasing. Its change from $\eta=1$ to 3 is $-3y-0.5=-0.2$. Dividing by $3+1$ gives the reported margin $-0.05$. Even if both errors act in the favorable direction, 0.03 per sample is insufficient.

With **unit mass** and only the first sample fixed, [the interpolation disk](../../docs/diagnostics.md#one-unknown-frequency) from `pick_disk` has center $-7i/30$ and radius $1/15$ at $3i$. To check its vertical extent, put $X=1/(1+E^2)$. Its mean is $1/2$. Then $-y$ is the mean of $3X/(1+8X)$, a concave function on $[0,1]$. Its chord and its value at the mean give $1/6\le -y\le 3/10$. The lower limit requires weight escaping to infinity.

As an independent reference, two lines of equal weight at $\pm1$ give $G(z)=z/(z^2-1)$. Check $G^R(0)=0$ along with both imaginary-axis samples. The second row passes the Pick test but disagrees with this particular reference. The moments $(1,0,1)$ saturate $M_2\le D^2 M_0$ for support $[-D,D]$ at $D=1$ and violate it for $D=0.9$.

Suppose instead that only the three moments are independently known. Since $3/(9+x)$ is convex for $x\ge0$, Jensen's inequality applied to $x=E^2$ gives $-\mathrm{Im}\thinspace G(3i)\ge3/(9+M_2)=0.3$. Thus **no** normalized positive measure with these moments can give $y=-0.25$. Even the error interval in the last row excludes $-0.3$ and all more negative values.

The columns are $y$, the smaller Pick eigenvalue, $|y+0.3|$, indicators for a failed or inconclusive Pick test and an indicator for failure of the joint Gram test in `check_joint`. The second input column is a deterministic error bound, not a standard deviation.

![The shaded region violates Pick positivity for exact data. Only one sample pair agrees with the specified two-line spectrum.](../../docs/figures/causal-samples.png)
