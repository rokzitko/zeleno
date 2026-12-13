# BCS coherence peaks on a tight-binding chain

Take a half-filled normal chain with dispersion $\xi_k=-D\cos k$ and impose a uniform real singlet gap $\Delta$. The input gives $\Delta$, the upper quasiparticle threshold $B=\sqrt{D^2+\Delta^2}$ and the mesh size in panels. This is a mean-field spectrum per spin.

The term odd in $\xi_k$ cancels in the local electron propagator. Integrating $z/(z^2-\Delta^2-\xi_k^2)$ over momentum gives

$$
G(z)=\frac{z}{\sqrt{z^2-\Delta^2}\sqrt{z^2-B^2}},\qquad
A(E)=\frac{|E|}{\pi\sqrt{(E^2-\Delta^2)(B^2-E^2)}} .
$$

Each root tends to $z$ at infinity. The density is supported on $\Delta<|E|<B$. The inner divergence is the coherence peak; the outer one comes from the normal band edge. Both are integrable. Store finite values of $E/[\pi\sqrt{(E+\Delta)(E+B)}]$ on the positive band and reflect. Sampling either infinity or adding a small lifetime would change the calculation.

Read the output as panel count, mass, $\mathrm{Im}\thinspace G(i)$, $\mathrm{Re}\thinspace G(0.5)$ and $\mathrm{Im}\thinspace G(1.5)$. The exact values are $1,-1/\sqrt{10},-2/\sqrt{45},-6/\sqrt{35}$. The last frequency is a knot on both meshes, while the other quantities test convergence of integrals.
