# Apparent orbital coherence from a finite spectral cutoff

A finite measurement interval can exclude weight in only one orbital channel. In a rotated basis this produces an apparent off-diagonal density matrix even when the exact occupations are identical. The input specifies two inverse temperatures.

## A bound state and an extended channel

For $v=(1,i)^T/\sqrt2$ the orthogonal projectors are $P=vv^\dagger$ and $Q=I_2-P$. The fermionic spectrum is

$$
A(E)=Q\delta(E)+P a(E),\qquad
a(E)=\begin{cases}
1/4 & |E|\le1,\\
1/(4E^2) & |E|>1.
\end{cases}
$$

The compact `MatrixSpectrum` contains the pole and the constant part. Its regular value at zero is $P/4$, its integrated weight $Q+P/2$ and its second moment $P/6$. The completed second moment diverges. At $z=i$ the compact and completed propagators are $-i(Q+\pi P/8)$ and $-i(Q+P/2)$. The code checks both matrices, including their phases.

Every channel is even in energy. Since $f(E)+f(-E)=1$, the occupation is half the available spectral weight. Truncation gives $n=I_2/2-P/4$ and hence $n_{01}=i/8$. The coefficient list `[zero, zero, p/4]` restores the missing weight. The completed occupation and $-G(\beta^-)$ are both $I_2/2$.

## An odd tail in a bosonic observable

A second example concerns a fluctuating mode with commutator density $P b(E)$, where $b(E)=E$ for $|E|\le1$ and $b(E)=1/E^3$ outside. There is no static term. The trace of its midpoint function is

$$
B=-\int_0^1\frac{E}{\sinh(\beta E/2)}\thinspace dE
-\int_1^\infty\frac{1}{E^3\sinh(\beta E/2)}\thinspace dE.
$$

The odd density cancels the odd denominator of the midpoint kernel. Replacing the signed inverse cube by $1/|E|^3$ would lose the second term. The code checks the complex $(0,1)$ entry independently via the scalar interface.

![Apparent orbital coherence at a symmetric fermionic cutoff and the omitted bosonic contribution at fixed cutoff. Only the latter is suppressed by cooling.](../../docs/figures/matrix-thermal.png)

For a symmetric cutoff $L\ge1$ the omitted fermionic weight is $P/(2L)$, giving $\mathrm{Im}\thinspace n_{01}=1/(8L)$ at any temperature. The bosonic comparison keeps $L=1$ fixed.

## Expected results

| $\beta$ | Imaginary $n_{01}$ compact | Full | Full $n_{00}$ | Compact $B$ | Full $B$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 0.125 | 0 | 0.5 | -0.948062 | -1.187274 |
| 8 | 0.125 | 0 | 0.5 | -0.142764 | -0.148288 |

The occupation error persists as $T\to0$ because the omitted states far below the Fermi level remain occupied. The bosonic midpoint kernel, by contrast, suppresses high energies exponentially. Agreement at the midpoint is therefore a weak test of spectral completeness.
