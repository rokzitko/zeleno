# Spectral normalization at the NRG broadening crossover

The logarithmic discretization in NRG gives approximately constant relative energy resolution away from zero. Near the thermal scale a Gaussian of fixed energy width is often used instead. Although both kernels are normalized, the normalization of their weighted sum depends on the energy argument of the mixing function.

## Dependence on transition energy or observation frequency

Each input row specifies the run index, transition energy and integrated weight before averaging. Each of the two twists carries unit weight. The twist-averaged weights are $0.35,0.25,0.15,0.25$ at $E=-0.2,0,0.05,0.2$, respectively. The parameters are $\alpha=0.4$ and $\omega_0=T=0.1$.

For a line at $e$ the kernel is $K=h(x)L+[1-h(x)]G$, where $G=\exp[-(\omega-e)^2/\omega_0^2]/(\omega_0\sqrt\pi)$ and

$$
h(x)=\exp[-(\min(0,\log|x/\omega_0|)/\alpha)^2],\qquad h(0)=0,
$$

$$
L=\frac{\exp[-(\log|\omega/e|/\alpha-\alpha/4)^2]}{\alpha\sqrt\pi\thinspace|\omega|}\quad(\omega e>0).
$$

Elsewhere $L=0$. For `Crossover.peak` the argument is $x=e$, so the mixing fractions are constant under integration over $\omega$. For `Crossover.output` the argument is $x=\omega$ and the integral of the mixed kernel need not be unity.

![Two prescriptions for the crossover. The output-frequency prescription suppresses the tails of the broadened elastic line.](../../docs/figures/nrg-crossover.png)

## Expected results

Selected rows from `reference.dat`, evaluated independently from the kernels at 55-digit precision:

| Frequency | Peak crossover | Output crossover |
|---:|---:|---:|
| -0.2 | 2.47115548 | 2.44376914 |
| 0 | 2.03683966 | 2.13156185 |
| 0.1 | 1.27510726 | 0.26962288 |
| 0.2 | 1.85615313 | 1.74556211 |

## Contribution of the elastic line

At $\omega=\omega_0$ the output-frequency prescription is purely logarithmic, so the zero-energy line contributes nothing. In the peak prescription the same line contributes $0.25e^{-1}/(\omega_0\sqrt\pi)\simeq0.519$ and retains an integrated weight of $0.25$. Multiplication of the Gaussian by $1-h(\omega)$ in the output-frequency prescription reduces this weight to approximately $0.170$. Numerical determination of the deficit requires a finer mesh than the six tabulated frequencies, extending over several Gaussian widths on either side of zero.
