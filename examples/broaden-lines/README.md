# Broadening a discrete line spectrum

Each row specifies a transition energy and its integrated spectral weight. The weights sum to unity. The broadened spectral density $A(\omega)=\sum_j p_j K(\omega,E_j)$ is evaluated on 1025 points. The frequency column is followed by the densities for the following kernels:

1. A Gaussian $e^{-u^2}/(b\sqrt{\pi})$, with $u=(\omega-E)/b$ and $b=0.08$. Its standard deviation is $b/\sqrt{2}$.
2. A Lorentzian $1/[\pi b(1+u^2)]$ with half-width $b=0.08$, equivalent to evaluating the pole at $\omega+ib$.
3. A Gaussian in $\log|\omega/E|$ with dimensionless width 0.22, restricted to equal signs. Its density includes the Jacobian $1/|\omega|$.

![Four lines broadened with three kernels](../../docs/figures/broaden-lines.png)

The reference uses normal probability densities and complex resolvents. All three kernels conserve spectral weight on the full real axis. The integrals over $[-2,2]$ illustrate the appreciable loss of weight in the Lorentzian tails. At fixed logarithmic width the line at $0.125$ is narrower in energy than the line at $0.5$ and requires finer sampling. The logarithmic kernel is undefined at zero transition energy; an elastic contribution must be retained as a delta function or broadened on a linear scale.
