# Repairing a noisy set of lines

The spectral sum and first moment for this orbital are known independently: $M_0=1$, $M_1=0$. `input.dat` gives energies, measured masses and independent errors. Setting the negative central weight to zero alone would give $M_0=0.84$ and $M_1=-0.12$. The constrained fit adjusts the other four lines, giving more freedom to the outer pair. Output columns are energy, fitted mass and signed change in standard deviations.

The central line reaches the positivity bound. For the other lines the minimum has $w'_j-w_j=\sigma_j^2(a+bE_j)$, where $a=0.16/0.0232$ and $b=0.12/0.0208$. Evaluate `fit.spectrum(z)` to obtain both quadratures from these residues. A fitted zero alone does not establish a physical gap.
