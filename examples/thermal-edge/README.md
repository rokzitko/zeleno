# A divergent band edge and a static fluctuation

An integrable divergence of the fermionic DOS at the chemical potential and a strictly static bosonic fluctuation give qualitatively different low-temperature contributions to thermal averages. We consider two independent systems. Each input row specifies the inverse temperature $\beta$, static weight $C$ and oscillator energy $\Omega$.

## A fermion band starting at the chemical potential

The density diverges at its lower edge but the integral exists. `PowerBand` accepts the exponent $-1/2$ without sampling the singularity. For unit total weight,

$$
A(E)=\frac{1}{2\sqrt{E}},\quad 0<E<1,\qquad
n(T)=\int_0^1\frac{du}{e^{u^2/T}+1}=-G(\beta^-).
$$

The substitution is $E=u^2$. Scaling $u$ by $\sqrt T$ shows that the occupied weight vanishes as $\sqrt T$. At $E=1/4$ the density is one and $\mathrm{Im}\thinspace G^R=-\pi$, as printed in the comment line.

## A fluctuating bosonic coordinate

The commutator spectrum has weights $+1,-1$ at $\Omega,-\Omega$. A time-independent correlation $C$ has no commutator weight, but it survives in the thermal function:

$$
G_B(\beta/2)=-\frac{1}{\sinh(\beta\Omega/2)}-C,\qquad
G_B(i\nu_0)=-\frac{2}{\Omega}-\beta C .
$$

`boson(0.)` evaluates only the dispersive term. The program subtracts $\beta C$ explicitly in frequency space, and passes the positive correlation to `boson_time` in imaginary time.

![The fermion occupation vanishes as the square root of temperature. The static contribution to the bosonic midpoint survives at zero temperature.](../../docs/figures/thermal-edge.png)

## Expected results

| $\beta$ | $n$ | $G_B(\beta/2)$ | $G_B(i\nu_0)$ |
|---:|---:|---:|---:|
| 2 | 0.35244913 | -1.37599174 | -3.0 |
| 8 | 0.18951216 | -0.33166009 | -4.5 |

On cooling, the oscillator contribution to the midpoint decays exponentially. The constant $-0.25$ contributes $-0.25\beta$ to the zero-frequency component. For $C=0$ the last column would be independent of temperature and equal to $-2.5$. A zero-energy commutator pole would instead give a divergent Bose kernel.
