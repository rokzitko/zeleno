# An interaction quench with initial correlations

Two preparations of a half-filled interacting site can have identical one-particle occupations but different double occupancies. After a quench of the interaction, the lesser Green's function retains information about this initial two-particle correlation. The input specifies the initial and final interactions, inverse temperature, final time and number of intervals per contour branch.

## Conditional occupations

At half filling the isolated Hubbard atom has $H=U(n_\uparrow-1/2)(n_\downarrow-1/2)$. The opposite spin is conserved. Its two equally probable sectors give transition energies $\pm U/2$. For a sudden change from $U_i$ to $U_f$ at $t=0$ and $f=1/(1+e^{\beta U_i/2})$, the exact result is

$$
G^<(t,0)=\frac{i}{2}\left[f e^{-iU_f t/2}+(1-f)e^{iU_f t/2}\right].
$$

For a given occupation of the opposite spin, the conditional probability of occupying the measured spin state is $f$ if the opposite spin is present and $1-f$ if it is absent. Thus $\langle n_\uparrow n_\downarrow\rangle=f/2$. The two probabilities enter the equal-time occupation with equal coefficients but acquire different phases at finite times.

![The initial interaction acts on the vertical branch. Omitting that branch gives a finite error even in the limit of vanishing time step.](../../docs/figures/contour.png)

At fixed $U_f$ the real part of $G^<(t,0)$ changes sign on reversing $U_i$. The imaginary part is independent of the preparation.

## Initial state on the imaginary branch

In the basis of even and odd combinations of the two sectors, the one-particle Hamiltonian has zero diagonal entries and a hopping matrix element $U/2$. Eliminating the odd combination gives the exact contour self-energy $\Sigma(z,z')=U(z)g_0(z,z')U(z')/4$, where $g_0$ is the propagator of a half-occupied level at zero energy. The interaction on the imaginary branch is $U_i$. The real, mixed and vertical components thus have factors $U_f^2/4$, $U_f U_i/4$ and $U_i^2/4$, respectively. The zero level has lesser and greater values $+i/2$ and $-i/2$; the two one-sided limits on the vertical branch must likewise be stored separately.

## Expected results

For $U_i=1.1$, $U_f=1.4$, $\beta=2.5$ and $t=1.7$, the absolute errors in $G^<(t,0)$ are

| Intervals | Full contour | Real branches only |
|---:|---:|---:|
| 16 | 0.0004334855 | 0.27682738 |
| 32 | 0.0001083217 | 0.27682735 |
| 64 | 0.0000270773 | 0.27682735 |

Halving both spacings reduces the full-contour error approximately fourfold. Omitting the imaginary branch in this model amounts to replacing $f$ by $1/2$ in the continuum limit. The resulting error in the real part, $|f-1/2||\sin(U_ft/2)|=0.27682735\ldots$, persists at vanishing time step. For $U_i=0$ the imaginary branch of the self-energy decouples and the two calculations agree.
