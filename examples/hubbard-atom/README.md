# Half-filled Hubbard atom

Run `python example.py` or [compile the C++ version](../README.md).
For $H=U(n_\uparrow-1/2)(n_\downarrow-1/2)$ the Green function of either spin has equal residues at $\pm U/2$.
The three output columns are $\mathrm{Im}\thinspace G(i\pi/\beta)$, $G(\beta/2)$ and $G(0^+)$.
Their exact values are $-\omega_0/(\omega_0^2+U^2/4)$, $-1/[2\cosh(\beta U/4)]$ and $-1/2$.
Try omitting the known zeroth moment from the inverse transform: the finite symmetric sum at zero gives the average across the jump, rather than the right limit.
