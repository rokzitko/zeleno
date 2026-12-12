# Broadening a discrete line spectrum

Each row gives a transition energy and an integrated mass, with total mass one. Compute $A(\omega)=\sum_j p_j K(\omega,E_j)$ on 1025 points. After frequency the columns are:

1. A Gaussian $e^{-u^2}/(b\sqrt{\pi})$, with $u=(\omega-E)/b$ and $b=0.08$. Its standard deviation is $b/\sqrt{2}$.
2. A Lorentzian $1/[\pi b(1+u^2)]$ with half-width $b=0.08$, equivalent to evaluating the pole at $\omega+ib$.
3. A Gaussian in $\log|\omega/E|$ with dimensionless width 0.22, restricted to equal signs. Its density includes the Jacobian $1/|\omega|$.

![Four lines broadened with three kernels](../../docs/figures/broaden-lines.png)

The reference uses normal probability densities and complex resolvents. All kernels preserve mass on the whole line. Compare the printed masses on $[-2,2]$: the Lorentzian loses visible weight in its tails. The logarithmic kernel resolves the line at 0.125 more sharply than the one at 0.5. Refine the mesh before interpreting a narrow peak. A pole at zero requires a linear kernel or explicit treatment as a delta function.
