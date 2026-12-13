# Tunneling spectrum of two superconducting layers

We assume that the contributions of two superconducting layers to the tunneling spectrum add incoherently and are particle-hole symmetric. Each row specifies the positive threshold $\Delta_i$, the positive-energy continuum weight $m_i$ and the contribution to a common line at $0.25$, including the tunneling weights. Each continuum has width $L=1.5$:

$$
A_i(E)=\frac{m_i}{2\sqrt{L(E-\Delta_i)}},
\qquad \Delta_i<E<\Delta_i+L .
$$

![Positive-energy continua of the two layers and their sum. The two arrows denote the merged residues; only the discrete lines are broadened on the right.](../../docs/figures/heterostructure.png)

The two continua are translated to their respective thresholds before summation. At $1.75$ both layers contribute, giving $0.275/\sqrt{1.5}$. The four bands form two connected continua. Summation of coincident residues leaves two poles of weight $0.1$ each. Lorentzian broadening of the discrete lines alone with half-width $0.25$ gives a density of $0.4/\pi$ at zero, although the unbroadened spectrum is gapped.

The output gives the numbers of bands, connected continua and distinct levels, followed by the continuum density and the broadened line density. Merging nearby levels within an instrumental tolerance would also change their energies. Coherent interlayer mixing requires the matrix Green's function.
