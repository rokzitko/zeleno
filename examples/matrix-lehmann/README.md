# Orbital coherence from many-body matrix elements

Two independent spinless modes $d,f$ have energies $a,b$ relative to the chemical potential. The input columns are $a,b,\beta$. In the basis of the vacuum, $d^\dagger|0\rangle$, $f^\dagger|0\rangle$ and $d^\dagger f^\dagger|0\rangle$, the four energies are $0,a,b,a+b$. The minus sign in $f_{13}=-1$ (zero-based indexing) follows from fermionic anticommutation.

## Complex rotation

Use the operators $c_0=(d+f)/\sqrt{2}$ and $c_1=i(d-f)/\sqrt{2}$. The Lehmann calculation combines amplitudes as $\langle m|c_i|n\rangle\langle m|c_j|n\rangle^\ast$. Each transition energy occurs with the other mode both empty and full. Adding the two contributions gives a rank-one projector independent of temperature. In particular,

$$
A_{01}(E)=\frac{i}{2}[\delta(E-b)-\delta(E-a)].
$$

![Imaginary off-diagonal residues for the first two input rows, and the thermal coherence for both pairs of one-body energies.](../../docs/figures/matrix-lehmann.png)

The inverse has the form $zI-h$ with $h_{01}=i(b-a)/2$; the programs compare its constant term with minus the first moment. The spectrum has only poles, so `decompose_adaptive()` needs no continuum points. The occupation matrix $n_{ij}=\langle c_j^\dagger c_i\rangle$ has $n_{00}=[f_T(a)+f_T(b)]/2$ and $\mathrm{Im}\thinspace n_{01}=[f_T(b)-f_T(a)]/2$, where $f_T$ is the Fermi function.

The output gives $\beta$, $\mathrm{Im}\thinspace h_{01}$, $n_{00}$ and $\mathrm{Im}\thinspace n_{01}$. For $a=-1$, $b=1$ the diagonal occupation stays at $1/2$ while the coherence approaches $-i/2$ on cooling. Reversing the conjugation would leave the diagonal unchanged and reverse the sign of the hopping.
