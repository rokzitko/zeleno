# Closure of the excitation gap by overlapping impurity bands

Two impurity bands centered at $\pm e$ have a common half-width $w$ and fixed weight $0.1$ each. The host continuum begins at $|E|=1$. The input specifies $e$ and $w$ relative to a chemical potential of zero.

![The two subgap densities add where they overlap. The dot marks the density at the chemical potential, including the touching case.](../../docs/figures/gap-closing.png)

The central gap has width $2\max(e-w,0)$. The output gives $w$, the number of connected components of the support, the gap width, the density at zero and the integrated subgap weight. At $w=e$ the two impurity bands touch, reducing the number of components from four to three. Their common one-sided density gives $A(0)=0.2$. For $w>e$ the two densities add throughout the overlap region. The integrated subgap weight remains $0.2$.

The gap is determined from the support of the unbroadened spectrum. Lorentzian broadening would produce a finite density at zero even for isolated subgap poles. Closure of the excitation gap does not by itself imply the disappearance of the superconducting order parameter.
