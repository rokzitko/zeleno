# How the NRG crossover changes spectral weight

Run `python example.py` or [compile the C++ version](../README.md).
The two twists each carry unit weight. Averaging gives weights $0.35,0.25,0.15,0.25$ at
$E=-0.2,0,0.05,0.2$. Set $\alpha=0.4$ and $\omega_0=T=0.1$.

At $\omega=\omega_0$ the output-frequency prescription is purely logarithmic, so the zero-energy
line contributes nothing. In the peak-frequency prescription that line contributes a Gaussian
of area $0.25$ at all widths. Compare the last two columns, evaluated independently from
the kernel formulas at 55-digit precision. The six frequencies are probes, not an integration grid.
