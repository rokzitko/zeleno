# Scientific validation

The installed package can reproduce a comparison of the same interacting Anderson impurity solved by numerical renormalization group (NRG) and continuous-time quantum Monte Carlo in the hybridization expansion (CT-HYB). Smaller calculations test the spectral algebra, thermal sums, matrix phases and real-time dynamics against independent results.

```sh
python -m zeleno.validate
python -m zeleno.validate --json > validation.json
```

Both commands run offline with NumPy and Zeleno. A nonzero exit status signals a failed comparison or an input error. Each numerical test gives a discrepancy and an upper limit. The JSON record includes `passed`, `build`, platform and interpreter information, `checks` and the solver results. CI publishes these reports for scalar and Eigen builds. Eigen adds two anomalous-propagator checks. The references are in `python/zeleno/_references.py`; the comparisons and tolerances are in `python/zeleno/validate.py`.

**What a passing report means.** The library reproduces the specified observables to the stated tolerances and detects the deliberate inconsistencies. Exact identities, numerical approximations and external solver comparisons have different error scales. A successful regression can include a **failed physical test on the input**, as in the NRG example below.

## One Anderson impurity, two solvers

Let the half-bandwidth be one and the chemical potential zero. The local Hamiltonian is $H_d=\epsilon_d(n_\uparrow+n_\downarrow)+Un_\uparrow n_\downarrow$ with $U=0.6$, $\epsilon_d=-0.3$. Take $\beta=128$ and a flat hybridization $-\mathrm{Im}\thinspace\Delta^R(E)=\Gamma=0.1$ for $|E|<1$, zero outside. The hybridization spectral density is $\Gamma/\pi$. For $\omega>0$ the two solvers therefore have the same Weiss field:

$$
\Delta(i\omega)=-\frac{2i\Gamma}{\pi}\arctan(1/\omega),\qquad
\mathcal G_0^{-1}(i\omega)=i\omega+U/2-\Delta(i\omega).
$$

Using a constant $-i\Gamma$ at positive Matsubara frequencies would change the bath. The comparison uses the first eight positive frequencies $\omega_n=(2n+1)\pi/\beta$, the per-spin Green's function and the local double occupancy $D$. There is no analytic continuation, broadening or adjustment of the measured masses.

| Observable | NRG | CT-HYB | CT-HYB standard error |
|---|---:|---:|---:|
| $-\mathrm{Im}\thinspace G(i\omega_0)$ | 5.336531 | 5.328867 | 0.020230 |
| $-\mathrm{Im}\thinspace G(i\omega_3)$ | 2.547860 | 2.562236 | 0.004354 |
| $-\mathrm{Im}\thinspace G(i\omega_7)$ | 1.757168 | 1.766832 | 0.003340 |
| $\langle n_\sigma\rangle$ | 0.500000 | 0.500793 | 0.000463 |
| $D$ | 0.106506 | 0.106961 | 0.000757 |

![Anderson impurity at half filling. Left: transform of the averaged NRG weights and spin-averaged CT-HYB data. Right: their difference, CT-HYB minus NRG in the plotted quantity. Bars denote one Monte Carlo standard error.](figures/solver-comparison.png)

### NRG spectral and thermal measurements

NRG Ljubljana 2026.12 uses charge and spin symmetry (`QS`), discretization `Z`, $\Lambda=2$, and four equal-weight twists $z=1/4,1/2,3/4,1$. The nominal truncation is `keep=800` multiplets with `Nmax=26`. The near-degeneracy safeguard can retain additional multiplets. The full density matrix (FDM) yields both direct Matsubara values and integrated spectral weights, saved at 300 logarithmic bins per decade down to `emin=1e-10`. For the total dot number $N_d$ the independent thermal estimate is $D=(\langle N_d^2\rangle-\langle N_d\rangle)/2$.

Zeleno averages the **signed weights** at common bin energies and evaluates their Cauchy transform. The first direct FDM value of $-\mathrm{Im}\thinspace G$ is 5.336521. Across the eight frequencies the maximum absolute difference between the two NRG paths is $9.82\times10^{-6}$, or $5.06\times10^{-7}$ after multiplication by the respective $\omega_n$. The latter suppresses the dimensional $1/\omega_n$ scale. The regression limit $1.6\times10^{-5}$ also applies separately to each twist. This comparison tests binning and the transform; both measurements use the same truncated eigenstates.

The 19,800 input bins give 5,328 distinct energies after averaging. The mass differs from unity by $8.90\times10^{-13}$, yet **28 averaged weights are negative**. Their absolute sum is $1.94\times10^{-10}$. `diagnose_fermion` correctly reports failed pole positivity. The suite checks this diagnosis against the signs and separately limits the negative mass to $10^{-8}$. This limits its contribution to $\omega_n |G(i\omega_n)|$ since $\omega_n/|i\omega_n-E|\le1$. It does not justify applying positive-measure bounds to these lines. The tests of normalization and agreement between spectral and thermal occupations use $10^{-9}$ absolute tolerance.

### CT-HYB uncertainties and comparison

TRIQS 4.0.2 with CT-HYB 4.0.1 uses 16 separately seeded chains. Each has 5,000 warm-up cycles and 100,000 measurement cycles of 50 updates, with 512 positive Matsubara frequencies and 4,097 imaginary-time points. The generator verifies the Weiss field before solving. It records both spin blocks of `G_iw_raw`, the density-matrix traces of $n_\uparrow,n_\downarrow,n_\uparrow n_\downarrow$ and the average sign, which was one in each run.

Average the two spins **within** each chain, then take the sample standard deviation over chains divided by $\sqrt{16}$. The spin-difference checks also use paired measurements. The errors at different frequencies are correlated. The largest difference of the plotted means is about 3.30 CT-HYB standard errors at $n=3$. The error bars exclude systematic effects in both solvers. In particular, varying the twist at fixed $\Lambda$ and truncation does not measure the continuum-limit error.

For half filling, zero real part and spin symmetry, the regression allows four measured standard errors. For the cross-solver comparison the criteria are

$$
\omega_n|\mathrm{Im}\thinspace(G_{\rm CT}-G_{\rm NRG})|
\le 0.01+4\omega_n s_n,\qquad
|D_{\rm CT}-D_{\rm NRG}|\le 0.005+4s_D ,
$$

where $s_n,s_D$ are Monte Carlo standard errors. The fixed allowances are regression tolerances for the chosen solver parameters, **not** estimated systematic uncertainties or confidence intervals. The largest ratio to the first allowance is 0.2385. To regenerate the data use the [solver instructions](https://github.com/rokzitko/zeleno/tree/main/benchmarks) and `python -m zeleno.validate --data-dir new-data`. The packaged files contain the individual twists and chains.

### Perturbative spectra

The companion [SIAM-PT calculation](https://github.com/rokzitko/SIAM-PT/blob/main/docs/validation.md) compares a fourth-order real-time expansion with these measurements at the same finite bandwidth. A second calculation at $U/\Gamma=12$ uses eight NRG twists. Both real-frequency comparisons evaluate the signed NRG measure and the perturbative Green's function at the same $\omega+i\eta$. The [benchmark](https://github.com/rokzitko/SIAM-PT/tree/main/benchmarks) also checks `second_order` against an independent time integral and measures resonance widths with `central_peak`.

## Independent small-system references

### Non-symmetric impurity and the interaction energy

With one bath orbital per spin, use $\epsilon_d=-0.26$, $U=0.8$, $\epsilon_b=0.18$, hopping $V=0.32$ and $\beta=9$. In the 16-dimensional Fock space the bit order is impurity up, impurity down, bath up, bath down, starting at the least significant bit. An annihilation operator acquires a sign for each occupied lower bit. NumPy diagonalizes the Hamiltonian and forms the thermal density matrix directly. The resulting $n=0.468230794$ and $D=0.114793084$ test the [impurity audit](diagnostics.md) away from half filling.

The reference evaluates both operator orderings separately for every initial eigenstate. Zeleno forms a Lehmann measure for $G$ and the mixed correlator $F$ of $Un_\downarrow d_\uparrow$ with $d_\uparrow^\dagger$. The ratio $F/G$ must agree with $z-\epsilon_d-V^2/(z-\epsilon_b)-G^{-1}$. The spectral occupation, the sum of $\Sigma G$ and the three complex-frequency comparisons use absolute tolerances from $2\times10^{-13}$ to $2\times10^{-12}$. Sixteen positive samples and the first two moments beyond normalization bound the occupation to approximately $[0.468046,0.468398]$.

Deliberately omitting $Un$ from $\Sigma$ must fail both the Hartree and Dyson checks. Further controls use incompatible moments and samples, a Dyson subtraction with no resolved relative digits, and the known $2/3$ pole residue of the [two-band semiconductor](../examples/spectral-bounds/).

### Pairing and phase conventions

Add $\lambda d_\uparrow^\dagger d_\downarrow^\dagger+\bar\lambda d_\downarrow d_\uparrow$ with $\lambda=0.48+0.36i$ to a symmetric dot with $U=0.8$. The lower even state lies $E_A=|\lambda|-U/2=0.2$ below the odd doublet. At $\beta=200$ the first thermal correction is of order $e^{-40}$. The addition pole has weight $1/2$. For the spinor $(d_\uparrow,d_\downarrow^\dagger)^T$ the zero-temperature anomalous propagator is

$$
G_{12}(z)=\frac{\lambda}{|\lambda|}\frac{E_A}{z^2-E_A^2}.
$$

Conjugating the phase leaves the line positions unchanged but fails this test. The Eigen build also checks the entire Nambu propagator for the non-symmetric interacting dot with the same pairing on its **bath** orbital instead, against the direct thermal sum. These are a static induced pairing and a finite bath, respectively.

### Self-consistency, perturbation theory and time evolution

- **[Falicov–Kimball DMFT](../examples/falicov-kimball/).** Bisection of the spectral lattice equation is compared with the causal root of the impurity cubic for $U=0.6,1,1.4$. For half-bandwidth one, the critical DOS varies as $|\omega|^{1/3}$ at $U=1$. The suite estimates this exponent from the ratio at $8\times10^{-12}$ and $10^{-12}$, and checks the insulating self-energy residue $0.24$ at $z=10^{-7}i$. The homogeneous solution excludes charge order.
- **Second order in $U$.** For the constant noninteracting DOS $1/2$ on $[-1,1]$ at zero temperature, particle and hole phase space reduce the dynamical self-energy to the integral below. A direct 32-point Gauss–Legendre rule on each axis checks the [spectral convolution](diagrams.md) for $U=0.4$ at $0.45i$ and $0.85+0.4i$ to $10^{-7}$. This comparison concerns the coefficient through second order, not the exact interacting self-energy.

$$
\Sigma^{(2)}(z)=\frac{U^2}{8}\int_{[0,1]^3}
\left(\frac1{z-x-y-v}+\frac1{z+x+y+v}\right)
\thinspace dx\thinspace dy\thinspace dv .
$$

- **Hopping quench.** Initially uncoupled levels with energies $-0.3,0.5$ have occupations $0.8,0.1$. Switch on $H_{12}=0.7i$ and its Hermitian conjugate at time zero. With $S(t)=\exp(-iHt)$, the exact lesser function is $i[S(t)\mathrm{diag}(0.8,0.1)S^\dagger(t')]_{11}$. The contour Dyson solution on 81 points over $[0,2]$ differs by at most $2.22\times10^{-5}$ over all time pairs. The $3\times10^{-4}$ limit allows for time quadrature. This preparation has no initial intersite correlations.

### Method references

- A. Weichselbaum and J. von Delft, [full-density-matrix spectral functions](https://doi.org/10.1103/PhysRevLett.99.076402), *Phys. Rev. Lett.* **99**, 076402 (2007).
- R. Žitko and T. Pruschke, [energy resolution and discretization artifacts in NRG](https://doi.org/10.1103/PhysRevB.79.085106), *Phys. Rev. B* **79**, 085106 (2009).
- P. Werner *et al.*, [continuous-time impurity solver](https://doi.org/10.1103/PhysRevLett.97.076405), *Phys. Rev. Lett.* **97**, 076405 (2006).
- J. Seth *et al.*, [TRIQS/CTHYB](https://doi.org/10.1016/j.cpc.2015.10.023), *Comput. Phys. Commun.* **200**, 274–284 (2016).
- J. K. Freericks and V. Zlatić, [Falicov–Kimball model in dynamical mean-field theory](https://doi.org/10.1103/RevModPhys.75.1333), *Rev. Mod. Phys.* **75**, 1333 (2003).
