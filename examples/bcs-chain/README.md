# BCS coherence peaks on a tight-binding chain

We consider the mean-field spectrum per spin of a half-filled chain with normal-state dispersion $\xi_k=-D\cos k$ and a uniform real singlet gap $\Delta$. The input specifies $\Delta$, the upper quasiparticle threshold $B=\sqrt{D^2+\Delta^2}$ and the number of mesh intervals.

The term odd in $\xi_k$ cancels in the local electron propagator. Integrating $z/(z^2-\Delta^2-\xi_k^2)$ over momentum gives

$$
G(z)=\frac{z}{\sqrt{z^2-\Delta^2}\sqrt{z^2-B^2}},\qquad
A(E)=\frac{|E|}{\pi\sqrt{(E^2-\Delta^2)(B^2-E^2)}} .
$$

![The superconducting gap opens at the Fermi points. The resulting inner coherence peaks coexist with the outer band-edge singularities.](../../docs/figures/bcs-chain.png)

Each root is asymptotic to $z$ at infinity. The density is supported on $\Delta<|E|<B$. The inner divergence is the BCS coherence peak; the outer one originates at the normal-state band edge. Both are integrable. The positive-energy band is specified by the finite prefactor $E/[\pi\sqrt{(E+\Delta)(E+B)}]$ and two inverse-square-root factors. Reflection gives the negative-energy band without introducing a lifetime broadening.

The output gives the number of intervals, the integrated weight, $\mathrm{Im}\thinspace G(i)$, $\mathrm{Re}\thinspace G(0.5)$ and $\mathrm{Im}\thinspace G(1.5)$. The exact values of the last four quantities are $1,-1/\sqrt{10},-2/\sqrt{45},-6/\sqrt{35}$. The frequency $1.5$ is a knot on both meshes, whereas the other observables test convergence of spectral integrals.
