# How the NRG crossover changes spectral weight

NRG resolves **relative** energy differences away from zero. Near the thermal scale one often switches to a Gaussian of fixed energy width. Does a smooth mixture of two normalized kernels still preserve the spectral sum rule?

## Where to evaluate the mixing fraction

Run `python example.py` or compile `example.cpp`. Each row gives the run index, energy and integrated mass before averaging.
The two twists each carry unit weight. Averaging gives weights $0.35,0.25,0.15,0.25$ at
$E=-0.2,0,0.05,0.2$. Set $\alpha=0.4$ and $\omega_0=T=0.1$.

For a line at $e$ the kernel is $K=h(x)L+[1-h(x)]G$, where $G=\exp[-(\omega-e)^2/\omega_0^2]/(\omega_0\sqrt\pi)$ and

$$
h(x)=\exp[-(\min(0,\log|x/\omega_0|)/\alpha)^2],\qquad h(0)=0,
$$

$$
L=\frac{\exp[-(\log|\omega/e|/\alpha-\alpha/4)^2]}{\alpha\sqrt\pi\thinspace|\omega|}\quad(\omega e>0).
$$

Set $L=0$ otherwise. `Crossover.peak` uses $x=e$ so the mixing fractions are constant during integration over $\omega$. `Crossover.output` uses $x=\omega$, so neither integrated contribution is determined by the weight of the input line alone.

## Expected results

Selected rows from `reference.dat`, evaluated independently from the kernels at 55-digit precision:

| Frequency | Peak crossover | Output crossover |
|---:|---:|---:|
| -0.2 | 2.47115548 | 2.44376914 |
| 0 | 2.03683966 | 2.13156185 |
| 0.1 | 1.27510726 | 0.26962288 |
| 0.2 | 1.85615313 | 1.74556211 |

## Follow just the zero mode

At $\omega=\omega_0$ the output prescription is purely logarithmic, so the zero-energy line contributes nothing. In the peak prescription that line still contributes $0.25e^{-1}/(\omega_0\sqrt\pi)\simeq0.519$. Integrated over the full axis it retains area $0.25$; the output prescription multiplies its Gaussian by $1-h(\omega)$ and leaves only about $0.170$. The six probes are not an integration grid. To measure this deficit numerically, isolate the zero mode and refine a mesh spanning several Gaussian widths on both sides.
