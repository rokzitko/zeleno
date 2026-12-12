# How much history does a coherent bath require?

Eliminating a single orbital produces an environment with no decay of its retarded memory. This is a stringent test of a finite history approximation. Compile `example.cpp` or run `python example.py`. Each row gives the propagation time, the memory cutoff and the number of uniform time intervals. Hopping sets the energy unit.

## From a dimer to a causal integral equation

Start with two uncoupled zero levels, both half occupied and uncorrelated. Turn on unit hopping at time zero. Diagonalizing the dimer gives energies $\pm1$ with equal local weights. At positive lag $s$,

$$
g^R(s)=-i,\quad \Sigma^R(s)=1^2 g^R(s),\quad
K^R(s)=(g*\Sigma)^R(s)=-s,\quad G^R(s)=-i\cos s.
$$

`langreth` constructs the kernel from the full lesser and greater tables. `volterra` needs only the right-limit retarded triangles. Writing $G^R=-ix$ gives

$$
x(s)=1-\int_0^s(s-u)x(u)\thinspace du,
\qquad x(0)=1,\quad x'(0)=0.
$$

Differentiating twice gives $x''=-x$. Compare this solution with `contour_dyson`, then zero the self-energy samples beyond lag one and solve again. `diagnose_memory` compares the two evolutions over **all** time pairs.

## Expected results

| Steps | Error at $(2,0)$ | Maximum retarded drift | Integrated $x$ |
|---:|---:|---:|---:|
| 8 | 0.00476379 | 0.34147644 | 0.89998748 |
| 16 | 0.00118571 | 0.37917723 | 0.90697719 |
| 32 | 0.00029610 | 0.39953130 | 0.90871782 |
| 64 | 0.00007401 | 0.41003442 | 0.90915255 |

For an independent discrete reference use the trapezoid rule in the scalar equation. With step $h=2/N$, replace the factor $s-u$ in the cutoff calculation by $\min(s-u,1+h/2)$ at the knots: the last retained self-energy sample connects linearly to zero one step later.

## Three different intervals

The full solution converges quadratically, but the memory drift grows toward a nonzero limit. In continuous time the difference for $1<s<2$ is $x_{\rm short}-x=(s-1)\sin(s-1)/2$, reaching $0.420735\ldots$ at 2. Reducing the step cannot recover discarded history.

The final column instead integrates the **full** trajectory over the recorded interval and tends to $\sin 2=0.909297\ldots$. Direct `fourier`, the earlier-time column and the center-time trace agree here because the retarded function depends only on lag and all three span $[0,2]$. Shortening this observation window changes the integral without changing the trajectory.
