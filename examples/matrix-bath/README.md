# A bath with two noncommuting orbital matrices

In a multiorbital DMFT calculation the self-energy and the hopping need not be diagonal in the same basis. A stable scalar formula for the hybridization is useful only if we can preserve the order of its matrix factors. This dimer gives an independent answer without a Brillouin-zone sum.

## Site basis and parity basis

With Eigen enabled, build `example_matrix-bath` or run `python example.py`. `input.dat` lists positive imaginary-axis frequencies $\omega$ with $z=i\omega$. Two identical sites each have two orbitals.
The onsite matrix $h$ and hopping $t$ are Hermitian but do not commute:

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

Write $A=zI-h$, $G_\pm=(A\mp t)^{-1}$, $G=(G_++G_-)/2$ and $D=(G_+-G_-)/2$. The four lattice averages entering `matrix_lattice_hybridization` are $G,tD,Dt,tGt$. Eliminating the second site directly gives a check on the whole expression:

$$
\Delta=tGt-(tD)G^{-1}(Dt)=tA^{-1}t=A-G^{-1}.
$$

Indeed the site equations give $D=A^{-1}tG$ and $AG-tD=I$. Combining the corresponding right and left equations gives $G-DG^{-1}D=A^{-1}$. In general $tD\ne Dt$.

## Expected results

| $\omega$ | $\omega\mathrm{Re}\thinspace\Delta_{01}$ | $\omega\mathrm{Im}\thinspace\Delta_{01}$ | $-\omega\mathrm{Im}\thinspace\mathrm{Tr}\thinspace\Delta$ |
|---:|---:|---:|---:|
| 1 | 0.31818182 | -0.02272727 | 0.77272727 |
| 10 | 0.37982565 | -0.00311333 | 1.05853051 |
| $10^{12}$ | 0.375 | approximately 0 | 1.0625 |

## Which calculation loses precision?

As $\omega$ grows, $\Delta=t^2/(i\omega)+O(\omega^{-2})$. The imaginary entry $(t^2)_{01}=3i/8$ gives a **real** leading off-diagonal tail. The trace tends to the indicated scaled value $\mathrm{Tr}\thinspace t^2=17/16$. The diagnostic lines refer to the direct subtraction $A-G^{-1}$. At $10^{12}$, $G$ is nearly proportional to the identity and the solve is well conditioned. The subsequent subtraction can nevertheless erase the bath signal. The weighted expression avoids subtracting two matrices of order $\omega$.
