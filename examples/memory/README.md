# Memory truncation for a coherent bath

Eliminating a single orbital produces a retarded memory kernel that does not decay. This limit distinguishes the systematic error of a finite memory cutoff from the discretization error of the time evolution. Each row specifies the propagation time, the memory cutoff and the number of uniform time intervals. The hopping sets the energy unit.

## From a dimer to a causal integral equation

Two initially uncoupled levels at zero energy are half occupied and uncorrelated. At time zero a unit hopping is switched on. The dimer has eigenenergies $\pm1$ with equal local weights. At positive lag $s$,

$$
g^R(s)=-i,\quad \Sigma^R(s)=1^2 g^R(s),\quad
K^R(s)=(g*\Sigma)^R(s)=-s,\quad G^R(s)=-i\cos s.
$$

`langreth` constructs the kernel from the full lesser and greater tables. `volterra` needs only the right-limit retarded triangles. Writing $G^R=-ix$ gives

$$
x(s)=1-\int_0^s(s-u)x(u)\thinspace du,
\qquad x(0)=1,\quad x'(0)=0.
$$

Differentiating twice gives $x''=-x$. The full solution of `contour_dyson` can thus be compared with the analytic result and with a second calculation in which the self-energy is set to zero for lags greater than one. `diagnose_memory` compares the two evolutions over all pairs of times.

![Full and truncated evolution agree up to the memory cutoff. Refining the time mesh reduces the integration error but leaves a finite drift.](../../docs/figures/memory.png)

## Expected results

| Steps | Error at $(2,0)$ | Maximum retarded drift | Integrated $x$ |
|---:|---:|---:|---:|
| 8 | 0.00476379 | 0.34147644 | 0.89998748 |
| 16 | 0.00118571 | 0.37917723 | 0.90697719 |
| 32 | 0.00029610 | 0.39953130 | 0.90871782 |
| 64 | 0.00007401 | 0.41003442 | 0.90915255 |

An independent discrete reference follows from the trapezoidal rule applied to the scalar equation. At step $h=2/N$, the cutoff replaces the factor $s-u$ at the knots by $\min(s-u,1+h/2)$ because the last retained self-energy sample connects linearly to zero one step later.

## Time step, memory cutoff and observation time

The full solution converges quadratically, but the memory drift grows toward a nonzero limit. In continuous time the difference for $1<s<2$ is $x_{\rm short}-x=(s-1)\sin(s-1)/2$, reaching $0.420735\ldots$ at 2. Reducing the step cannot recover discarded history.

The final column instead integrates the **full** trajectory over the recorded interval and tends to $\sin 2=0.909297\ldots$. Direct `fourier`, the earlier-time column and the center-time trace agree here because the retarded function depends only on lag and all three span $[0,2]$. Shortening this observation window changes the integral without changing the trajectory.
