# An interaction quench with initial correlations

Two initial states of a half-filled interacting site can have identical one-particle occupations but different double occupancies. Does specifying $n_\uparrow(0)=1/2$ suffice to predict the lesser Green function? Run `python example.py` or compile `example.cpp`. The columns are initial and final interactions, inverse temperature, final time and intervals per branch.

## Conditional occupations

At half filling the isolated Hubbard atom has $H=U(n_\uparrow-1/2)(n_\downarrow-1/2)$. The opposite spin is conserved. Its two equally likely sectors give transition energies $\pm U/2$. Switch $U_i$ to $U_f$ at $t=0$. For $f=1/(1+e^{\beta U_i/2})$ the exact result is

$$
G^<(t,0)=\frac{i}{2}\left[f e^{-iU_f t/2}+(1-f)e^{iU_f t/2}\right].
$$

The conditional probabilities are $f$ for an occupied opposite spin and $1-f$ for an empty one. They add to one for any $U_i$, but multiply different dynamical phases. In particular $\langle n_\uparrow n_\downarrow\rangle=f/2$.

## Encode the preparation on the contour

In the even and odd combinations of the two sectors the one-particle Hamiltonian has zero diagonal and hopping $U/2$. Eliminating the odd combination gives the exact contour self-energy $\Sigma(z,z')=U(z)g_0(z,z')U(z')/4$, where $g_0$ is a half-occupied zero level. On the imaginary branch use $U_i$. Thus the real, mixed and vertical components have factors $U_f^2/4$, $U_f U_i/4$ and $U_i^2/4$. The zero level has lesser and greater values $+i/2$ and $-i/2$; the two vertical limits must likewise be stored separately.

## Expected results

At $U_i=1.1$, $U_f=1.4$, $\beta=2.5$, $t=1.7$, compare absolute errors in $G^<(t,0)$:

| Intervals | Full contour | Real branches only |
|---:|---:|---:|
| 16 | 0.0004334855 | 0.27682738 |
| 32 | 0.0001083217 | 0.27682735 |
| 64 | 0.0000270773 | 0.27682735 |

Halving both spacings reduces the first error approximately fourfold. Dropping the initial branch in this construction is equivalent in the continuum limit to replacing $f$ by $1/2$. The missing real part has magnitude $|f-1/2||\sin(U_ft/2)|=0.27682735\ldots$. This discrepancy persists even at vanishing time step. Try $U_i=0$: then the imaginary branch of the self-energy decouples and both calculations agree.
