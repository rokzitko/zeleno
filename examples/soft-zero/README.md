# Does a pseudogap give a pole in the hybridization?

Take the normalized density $A_r(E)=(r+1)|E|^r/2$ for $|E|<1$ and zero elsewhere, with $r>0$. Symmetry gives $G^R(0)=0$ for every exponent in `input.dat`. The weight $Z$ of a possible line in $\Delta(z)=z-1/G(z)$ follows from the imaginary axis:

$$
Z=\lim_{\eta\downarrow0}[-\eta\thinspace\mathrm{Im}\thinspace\Delta(i\eta)]
=\left[(r+1)\int_0^1 E^{r-2}\thinspace dE\right]^{-1}.
$$

The integral diverges for $r\le1$, so $Z=0$ there. For $r>1$ it gives $Z=(r-1)/(r+1)$. The total bath weight is the second moment $(r+1)/(r+3)$ of the input. Subtract $Z$ to obtain the integrated continuum weight. At $r=2$, for example, the line carries $1/3$ and the continuum $4/15$.

![Exact pole weight and finite-resolution estimates. At the marginal exponent the estimate falls only as the inverse logarithm of the resolution.](../../docs/figures/soft-zero.png)

For $r=1$, the last column is $1/\log(1+\eta^{-2})-\eta^2$. Even $\eta=10^{-9}$ gives $0.02413$. Replacing this number by a residue would count part of the continuum twice. The reconstructed density has an integrable inverse logarithm at zero.

The columns are $r$, $Z$, total weight from the Laurent expansion and apparent weight at the input $\eta$. Both programs check the pole list and the integrated adaptive reconstruction separately. `reference.py` uses mpmath to integrate the original density on the imaginary axis.
