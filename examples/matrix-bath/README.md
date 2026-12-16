# Hybridization function for noncommuting orbital matrices

In multiorbital DMFT the self-energy and hopping matrices need not be diagonal in the same basis. The order of matrix products is therefore essential in expressions for the hybridization function. A two-site model permits a direct check by elimination of the second site.

## Site basis and parity basis

Each of the two identical sites has two orbitals. The input specifies positive frequencies $\omega$ on the imaginary axis, $z=i\omega$. The onsite matrix $h$ and hopping matrix $t$ are Hermitian but do not commute:

$$
h=\frac14\begin{pmatrix}
1 & 1+2i \\
1-2i & -1
\end{pmatrix},
\qquad t=\frac14\begin{pmatrix}
0 & 2i \\
-2i & 3
\end{pmatrix}.
$$

The even and odd sectors have Hamiltonians $h+t$ and $h-t$. The program averages the two resolvents
and their hopping-weighted products, keeping the order of the factors.

With $A=zI-h$, $G_\pm=(A\mp t)^{-1}$, $G=(G_++G_-)/2$ and $D=(G_+-G_-)/2$, the four lattice averages entering `matrix_lattice_hybridization` are $G,tD,Dt,tGt$. Eliminating the second site directly gives an independent expression:

$$
\Delta=tGt-(tD)G^{-1}(Dt)=tA^{-1}t=A-G^{-1}.
$$

Indeed the site equations give $D=A^{-1}tG$ and $AG-tD=I$. Combining the corresponding right and left equations gives $G-DG^{-1}D=A^{-1}$. In general $tD\ne Dt$.

![High-frequency limits of the scaled off-diagonal entry and the trace. The leading off-diagonal term is real on the imaginary axis.](../../docs/figures/matrix-bath.png)

## Expected results

| $\omega$ | $\omega\mathrm{Re}\thinspace\Delta_{01}$ | $\omega\mathrm{Im}\thinspace\Delta_{01}$ | $-\omega\mathrm{Im}\thinspace\mathrm{Tr}\thinspace\Delta$ |
|---:|---:|---:|---:|
| 1 | 0.31818182 | -0.02272727 | 0.77272727 |
| 10 | 0.37982565 | -0.00311333 | 1.05853051 |
| $10^{12}$ | 0.375 | approximately 0 | 1.0625 |

## Conditioning and high-frequency cancellation

At high frequency $\Delta=t^2/(i\omega)+O(\omega^{-2})$. The imaginary entry $(t^2)_{01}=3i/8$ produces a real leading off-diagonal term, and the scaled trace tends to $\mathrm{Tr}\thinspace t^2=17/16$.

The diagnostics refer to `matrix_hybridization`, which solves $G\Delta=GA-I$ with compensated dot products. At $\omega=10^{12}$, $G$ is nearly proportional to the identity. The solve is well conditioned and has a small residual, yet the cancellation in $A-G^{-1}$ leaves zero estimated decimal digits. The correction to $G$ due to hopping is of order $1/\omega^3$, below the precision of its diagonal entries. The weighted expression in the table retains $tGt$, already of order $1/\omega$.
