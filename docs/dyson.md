# Dyson equations and hybridization

Use one orthonormal basis for all propagators and correlators. At each frequency the scalar routines take complex numbers; the Eigen routines take square matrices of the same size. Pointwise estimators return the original result. Mesh diagnostics can also provide a separate copy with a damping floor.

## Extracting the self-energy

`dyson` and `self_energy` also accept two nonempty, equal-length sequences ordered on the same mesh. They return a `DysonSeries` with a complex `value` and real `cancellation` **array**, one entry per frequency. Pass the series directly to `diagnose_cancellation`. A singular input fails the whole operation.

For the same one-particle Hamiltonian and bath, let $G_0$ denote the propagator without the local interaction and $G$ the interacting propagator. Dyson's equation gives

$$
G=(G_0^{-1}-\Sigma)^{-1},\qquad \Sigma=G_0^{-1}-G^{-1}.
$$

`dyson(g0, sigma)` and `self_energy(g0, g)` return a `DysonResult` with `value` and `cancellation`. Near a pole the forward calculation forms $G_0/(1-G_0\Sigma)$, recovering product roundoff by fused multiply-add before the subtraction. With Eigen, `matrix_dyson(g0, sigma)` uses compensated dot products to form $(I-G_0\Sigma)G=G_0$. Inspect [cancellation and conditioning](diagnostics.md) separately: even a multiple of the identity can lose most of its digits in the subtraction.

The inverse calculation `matrix_self_energy(g0, g)` avoids subtracting two separately computed inverses. Multiply the second equation on the left by $G_0$ and on the right by $G$:

$$
G_0\Sigma G=G-G_0 .
$$

First solve $G_0 X=G-G_0$, then solve $G^{\mathsf{T}}\Sigma^{\mathsf{T}}=X^{\mathsf{T}}$. Reversing the matrix order gives a different result. For scalars with $|G-G_0|\le |G_0|/2$ we likewise subtract the propagators before dividing successively by $G_0$ and $G$. This avoids rounding away the difference in the two reciprocals. The cancellation diagnostic still measures sensitivity to the original input errors.

### A solvable inversion and its error

Take the half-filled atom with interaction $U$ measured relative to its Hartree shift. Then $G_0=1/z$ and $G=z/(z^2-U^2/4)$. Dyson inversion gives $\Sigma=U^2/(4z)$. In the unshifted convention the bare level is $-U/2$ and the inferred self-energy instead has a static term $U/2$. The dressed $G$ is identical. Agreement on the measured spectrum does not establish agreement on the choice of bare Hamiltonian.

For $U=2$ and $z=i/10$, $G_0=-10i$, $G=-0.0990099i$ and the centered self-energy is $-10i$. How does a small error enter? To first order in the measured deviations,

$$
\delta\Sigma=G^{-1}(\delta G)G^{-1}
-G_0^{-1}(\delta G_0)G_0^{-1}+O(\delta G^2,\delta G_0^2).
$$

For scalars and fixed $G_0$ the amplification of an **absolute** error in $G$ is $1/|G|^2$, about 102 here. This large factor near a zero of $G$ is distinct from the loss of relative precision at large $|z|$, where $G_0^{-1}$ and $G^{-1}$ nearly coincide. At $z=100i$ their magnitudes are 100 and 100.01, so the cancellation factor for their difference is 20001. If the measured quantities fluctuate together, propagate the paired bins through the inversion rather than adding the two errors independently.

## Symmetric equation-of-motion estimator

Let $d_i$ annihilate an impurity fermion in orbital $i$, including spin in the index when appropriate. Define $q_i=[d_i,H_{\mathrm{int}}]$. Write $G_{ab}$ for the matrix of Green functions of $a_i$ and $b_j^\dagger$, with the same frequency and thermal convention in every block. The required correlators are

$$
G=G_{dd},\quad F_l=G_{qd},\quad F_r=G_{dq},\quad C=G_{qq},\qquad
(\Sigma_H)_{ij}=\langle\lbrace q_i,d_j^\dagger\rbrace\rangle .
$$

The equations of motion give $F_l=\Sigma G$, $F_r=G\Sigma$ and $F_lG_0^{-1}=\Sigma_H+C$. Inserting $G_0^{-1}=G^{-1}+\Sigma$ gives

$$
\Sigma=\Sigma_H+C-F_lG^{-1}F_r .
$$

For the NRG estimator see F. B. Kugler, [Phys. Rev. B **105**, 245132 (2022)](https://doi.org/10.1103/PhysRevB.105.245132). Include the interaction coefficients in $q_i$ exactly once. For example, for $U n_\uparrow n_\downarrow$ one has $q_\uparrow=U n_\downarrow d_\uparrow$ and a spin-up Hartree shift $U\langle n_\downarrow\rangle$.

`improved_self_energy(hartree, g, left, right, composite)` returns a scalar complex number. Its last argument is the **full** correlator $C$, before subtraction. Python also accepts the old keyword `irreducible` for the same input.

`matrix_improved_self_energy(hartree, g, left, right, composite)` solves $GX=F_r$ and subtracts $F_lX$. At a fixed retarded frequency $F_r$ need not equal $F_l$ or $F_l^\dagger$. Keep both correlators. The static and dynamic contributions are summed with compensation, which cannot restore precision already lost in a measured correlator.

### Comparing estimators on the same grid

For scalar retarded data, `compare_self_energy(omega, hartree, g, left, right, composite, floor=0)` evaluates $F_l/G$ and the symmetric estimator on a common increasing grid. Supply a real Hartree term and complex correlators, including the full $C$. The `EstimatorComparison` contains `ratio` and `symmetric` scans retaining both `raw` and `corrected` samples. `max_difference` is the maximum absolute difference **before** clipping; `frequency` locates it. A zero of $G$ is an error. For exact data satisfying the equations of motion these estimates agree. Broadening and taking a ratio need not commute.

### Reconstructing from the spectral matrix

For reciprocal scalar correlators $F_l=F_r=F$ the spectral matrix of $d,q$ is real symmetric. Its Schur complement gives a different estimate of the signed imaginary part:

$$
S_{\mathrm{sp}}=\mathrm{Im}\thinspace C-
\frac{(\mathrm{Im}\thinspace F)^2}{\mathrm{Im}\thinspace G}.
$$

A positive semidefinite spectral matrix with $-\mathrm{Im}\thinspace G>0$ implies $S_{\mathrm{sp}}\le 0$. This estimate discards information in the real parts. In general it is **not** the imaginary part of the symmetric complex expression.

`spectral_self_energy(omega, hartree, g, f, composite)` uses $S_{\mathrm{sp}}$ throughout. To use it only at low energies, supply `crossover=(lo,hi)` with $0<l<h$. For $l<|\omega|<h$ form

$$
t=\frac{\log(|\omega|/l)}{\log(h/l)},\qquad
p=t^3(10-15t+6t^2),\qquad
S=(1-p)S_{\mathrm{sp}}+p\thinspace\mathrm{Im}\thinspace\Sigma_{\mathrm{sym}} .
$$

Below the interval $p=0$, above it $p=1$. A vanishing $\mathrm{Im}\thinspace G$ is an error wherever the spectral estimate is used. This prescription assumes a regular continuum; it does not recover isolated poles from gaps.

The routine returns a `SelfEnergyScan`. It reconstructs the real part from $S$ by Kramers–Kronig with the supplied Hartree term, repeating the reconstruction for $S$ capped at `-floor` if any points changed. Optional arguments after `crossover` are `floor=0`, `interpolation=Interpolation.linear`, `endpoint=KKEndpoint.physical`. A nonzero edge value, including one caused by a positive floor, requires an explicit endpoint prescription. Use `KKEndpoint.subtracted` to reproduce the NRG endpoint convention. The C++ mesh estimators are in `<zeleno/estimators.hpp>`.

### Which estimates agree after broadening?

In the [broadened Hubbard atom](../examples/estimator-comparison/) write $a=1/(\omega+1+0.3i)$ and $b=1/(\omega-1+0.1i)$. For the unshifted interaction convention take $G=(a+b)/2$, $F=b$, $C=2b$ and $\Sigma_H=1$. At zero frequency the following numbers all come from the **same** correlators:

| Construction | Result at zero |
|---|---|
| Ratio $F/G$ | $1.5-5i$ |
| Complex symmetric estimate | $1-5i$ |
| Spectral estimate of the damping alone | $0.145631\ldots$ |

The real shift of the ratio comes from using unequal widths. In contrast, the difference between the last two dampings persists even with equal widths. For a common width $\eta$ the complex expression gives damping $1/\eta$ at zero, whereas the spectral expression gives $\eta/(1+\eta^2)$. In the limit $\eta\to0^+$ the former resolves a pole and the latter tends to zero there. This is a useful failure case for applying a continuum prescription in a gap.

## From a local Green function to a bath

For a normal-state impurity with local one-particle Hamiltonian $h$, chemical potential $\mu$ and complex frequency $\nu$, define

$$
\zeta=(\nu+\mu)I-h-\Sigma(\nu),\qquad \Delta(\nu)=\zeta-G(\nu)^{-1}.
$$

`hybridization(zeta, g)` and `matrix_hybridization(zeta, g)` take the **assembled** $\zeta$. For a Nambu basis assemble the particle and hole blocks with the appropriate chemical-potential signs. The output is the complex $\Delta$; the retarded scalar damping is $-\mathrm{Im}\thinspace\Delta^R$, without a factor of $1/\pi$.

At large $|\nu|$, subtracting two terms of order $\nu$ to obtain a bath of order $1/\nu$ loses precision. If lattice data are available, use weighted resolvents instead.

### Exact DMFT check: a semicircular lattice

For a centered semicircular density of half-bandwidth $D=2t$ and a local self-energy, let $z=\nu+\mu-\Sigma(\nu)$ and $G_{\rm loc}=2/(z+\sqrt{z^2-D^2})$ with the branch asymptotic to $z$. Rationalizing the denominator gives

$$
t^2G_{\rm loc}^2-zG_{\rm loc}+1=0,\qquad
\Delta=z-G_{\rm loc}^{-1}=t^2G_{\rm loc}.
$$

Thus the lattice sum, Dyson subtraction and the bath obtained by multiplying $G_{\rm loc}$ by $t^2$ can be compared at the **same** input self-energy. No self-consistency iteration is needed to test this identity.

```python
import zeleno as z

for arg in (0j, 1j, 10j):
    g = z.semicircle(arg, 1.)
    bath = z.hybridization(arg, g)
    print(arg, g, bath.value, .25*g, bath.cancellation)
```

For $D=1$ the first row gives $G^R(0)=-2i$, $\Delta^R(0)=-i/2$; at $i$ the two values are about $-0.828427i$ and $-0.207107i$. At large $z$ the coefficient of $1/z$ in $\Delta$ is $D^2/4$, equal to the variance of the DOS. The proportionality to $G_{\rm loc}$ is special to the semicircle. The [asymmetric dimer](../examples/hybridization/) instead gives $\Delta=0.75/(z-0.5)$ even though $G_{\rm loc}$ has two lines.

### Single band

`lattice_hybridization(dos, z, normalization_tolerance=1e-10)` takes a `Spectrum` representing a real, nonnegative density of states per orbital and spin. Here $z=\nu+\mu-\Sigma(\nu)$ is the argument of the DOS Hilbert transform. **Do not subtract the band center from this argument.** The function requires positive mass $M_0$ with $|M_0-1|$ within the absolute tolerance and uses normalized averages over the supplied measure. It leaves the spectrum unchanged.

Let $m=\langle E\rangle$ and $G=\langle 1/(z-E)\rangle$. For numerical accuracy choose a real origin $c$ close to $m$ and form

$$
F=\left\langle\frac{E-c}{z-E}\right\rangle,\qquad
Q=\left\langle\frac{(E-c)^2}{z-E}\right\rangle .
$$

Since $F=(z-c)G-1$ and $Q=(z-c)F-(m-c)$, the bath satisfies

$$
\Delta=z-m-\frac{1}{G}
=\frac{F}{G}-(m-c)=Q-\frac{F^2}{G}.
$$

Zeleno centers the weights inside the integrals, retaining the small residual mean $\langle E-c\rangle$. It selects the weighted expression with the smaller cancellation factor. For a centered band with $m=c=0$, the ratio is simply $H_1/H_0$. The leading term at large $z$ is the band variance divided by $z$.

### Several orbitals

Write the lattice Hamiltonian as $h+T_k$, with $\langle T_k\rangle_k=0$. Assume a local self-energy and a normalized momentum average in a common orbital basis. With $G_k=(\zeta-T_k)^{-1}$, accumulate four matrices on the same mesh:

$$
G=\langle G_k\rangle_k,\quad L=\langle T_kG_k\rangle_k,\quad
R=\langle G_kT_k\rangle_k,\quad Q=\langle T_kG_kT_k\rangle_k .
$$

From $L=\zeta G-I$, $R=G\zeta-I$ and $Q=L\zeta$ it follows that

$$
\Delta=Q-LG^{-1}R .
$$

`matrix_lattice_hybridization(g, left, right, second)` takes these four averages in order. The combination is invariant under replacing $T_k$ in all numerators by $T_k+B$ for a constant matrix $B$, even when $B$ and $G_k$ do not commute. Centering the hopping reduces cancellation. In particular $Q$ involves $T_k$ on **both** sides of $G_k$.

These formulas require invertible local $G$. A zero of $G$ can signal a bath pole. The routines raise an exception at a singular solve; they do not prescribe a pole weight or add an imaginary regulator.

## Finding bound states of the local propagator

Given a local Hamiltonian $h$, hybridization $\Delta$ and self-energy $\Sigma$, write

$$
F(z)=G^{-1}(z)=zI-h-\Delta(z)-\Sigma(z).
$$

Put **all static terms** in $h$. Supply the two dynamic parts as spectral measures with nonnegative scalar or positive semidefinite matrix weights. Their masses have units of energy squared and need not equal one. The local basis is orthonormal. Call `bound_states(level, hybridization, lower, upper, self_energy=Spectrum())` or, with Eigen, `matrix_bound_states(level, hybridization, lower, upper, self_energy=None)`. The respective C++ headers are `<zeleno/bath.hpp>` and `<zeleno/matrix_spectrum.hpp>`. The matrix `level` must be Hermitian.

Search a finite **open** interval free of continuum weight in both dynamic inputs. A pole in either input partitions the search. Between such poles,

$$
F'(E)=I+\int\frac{dA_\Delta(x)+dA_\Sigma(x)}{(E-x)^2}
$$

is positive definite. The scalar equation has at most one root per subinterval. Each ordered eigenvalue increases in a matrix problem. Counting signs of the eigenvalues at the two ends locates crossings even when the determinant has the same sign at both ends. For an isolated zero with null-space basis $U$, the residue of $G$ is

$$
W_b=U[U^\dagger F'(E_b)U]^{-1}U^\dagger .
$$

The scalar result is $Z_b=1/[1-\Delta'(E_b)-\Sigma'(E_b)]$. A degenerate state gives one matrix residue. If a matrix input pole coincides with a zero in a different channel the regular block must also include the mixing correction derived below. Unresolved signs or multiplicities raise an error. A threshold itself is excluded.

```python
import zeleno as z

delta = z.Spectrum.from_bands([z.Band([-2,-1],[1,1]), z.Band([1,2],[1,1])])
p, = z.bound_states(0, delta, -1, 1)
print(p.energy, p.weight)   # 0, 0.5
```

Here reflection symmetry pins the zero at the chemical potential and $-\Delta'(0)=2\int_1^2 dx/x^2=1$. The search returns **local lines**. Combine them with the local continuum from the Dyson solution, accounting also for states in other gaps or outside the host. The hybridization density itself is generally different from the local spectral density. See the [dimerized chain](../examples/subgap-state/) and [Andreev states](../examples/matrix-andreev/). For correlated errors rebuild the dynamic measures and repeat the search within `jackknife`; check the number and identity of states in each replica before comparing residues.

## Isolated poles in scalar gaps

Let $dP(E)$ be the normalized, nonnegative spectral measure of a scalar propagator. Inside an open interval free of spectral weight, $G(x)$ is real and strictly decreasing:

$$
G(x)=\int\frac{dP(E)}{x-E},\qquad
G'(x)=-\int\frac{dP(E)}{(x-E)^2}<0 .
$$

There is exactly one zero $x_0$ if the one-sided limits at the left and right ends are respectively positive and negative. Otherwise the interval contains no zero. For $\Delta(z)=z-m-1/G(z)$ the singular part is

$$
\Delta_{\mathrm{pole}}(z)=\frac{R}{z-x_0},\qquad
R=-\frac{1}{G'(x_0)}>0 .
$$

The residue has units of energy squared. It is the weight of the delta function in $-\mathrm{Im}\thinspace\Delta^R/\pi$, or $|V|^2$ for a bath orbital coupled by $V$.

`bath_pole(spectrum, lower, upper)` searches one open interval. It returns a `Pole` with `energy` $x_0$ and `weight` $R$, or an empty optional (`None` in Python) if there is no interior zero. The endpoints may be discrete levels or band edges. Any positive spectral weight **inside** the interval is an error. `bath_poles(spectrum)` searches all gaps between connected components of the support and returns the poles in increasing energy order. Both accept the same `normalization_tolerance=1e-10` as `lattice_hybridization`. In C++ include `<zeleno/bath.hpp>`.

```python
import zeleno as z

dos = z.Spectrum(poles=[z.Pole(-1, .75), z.Pole(1, .25)])
pole = z.bath_pole(dos, -1, 1)
print(pole.energy, pole.weight.real)  # 0.5 0.75
```

For a purely discrete spectrum with $N$ distinct levels of positive weight there are $N-1$ interlacing bath poles. Their residues sum to the band variance. With a continuum, some weight can remain in the continuous part of the bath. A single vanishing knot does not split a band. Use unbroadened data: even a small positive background fills a gap. Each search evaluates the whole spectrum repeatedly; scanning all gaps of a discrete spectrum costs order $N^2$.

Zeleno bisects the gap and integrates the derivative on the same linear or Steffen panels as the propagator. It retains the displacement from the nearer endpoint when calculating $R$. If the reported energy would round to an endpoint or a boundary sign is unresolved, the search raises an exception. The sign check flags nonzero boundary values no larger in magnitude than $32\epsilon$ times the sum of absolute contributions, where $\epsilon$ is double-precision machine epsilon. At a band edge where the density vanishes, a computed zero is also inconclusive. A rounding error there can mimic an isolated pole.

**Which frequency is the pole in?** For a lattice DOS these are poles in the Hilbert-transform argument $z$. If $z=z(\nu)$ is analytic and $z(\nu_0)=x_0$ with $z'(\nu_0)\ne0$, the residue in $\nu$ is $R/z'(\nu_0)$. For a measured impurity spectrum the pole of $-1/G$ belongs entirely to the bath only when $\zeta$ is regular there. For example, the half-filled Hubbard atom with $U=2$ has $G(z)=z/(z^2-1)$ and $\zeta=z-1/z$. The pole of $-1/G$ at zero cancels against the self-energy contribution in $\zeta$: the atom has no bath.

### Separating bath and self-energy poles

At a common pole in the physical frequency $\nu$, Dyson's equation gives

$$
R_\Delta=R_{-G^{-1}}-R_\Sigma .
$$

Use the **local** self-energy of the retained orbitals. Do not subtract poles of an eliminated orbital or poles expressed in a different frequency variable. In a matrix calculation subtract the two matrices in the same basis before finding the surviving eigenmodes.

```python
import zeleno as z

atom = z.Spectrum(poles=[z.Pole(-1, .5), z.Pole(1, .5)])
row, = z.separate_bath_poles(z.bath_poles(atom), [z.Pole(0, 1)])
assert row.status == z.PoleStatus.cancelled and row.bath is None
```

`separate_bath_poles(inverse, self_energy, energy_tolerance=0, resolution=0)` takes a strictly energy-ordered list of inverse poles and the declared self-energy poles in the same search region. With Eigen, `separate_matrix_bath_poles` takes `MatrixPole` lists. Supply one nonzero positive (matrix: positive semidefinite) total residue per energy. Each declaration must match exactly one inverse pole within the absolute `energy_tolerance`, in energy units. Ambiguous or missing matches raise an exception. Choose this tolerance from the uncertainty in a known common position; proximity alone does not establish a shared pole.

Each `BathSeparation` or `MatrixBathSeparation` retains `inverse`, the optional matched `self_energy`, the unmodified `difference` of weights and a `status`. An undeclared self-energy residue is taken as zero. Only `resolved` gives a `bath` pole, at the inverse pole's energy.

- `cancelled`: all directions vanish to roundoff.
- `resolved`: the remainder has positive weight, possibly in only part of the original subspace.
- `unresolved`: at least one nonzero direction lies within the specified absolute residue `resolution` (energy squared).
- `inconsistent`: a negative direction exceeds both tolerances. This takes precedence over unresolved directions.

The numerical zero threshold is $64d\epsilon$ times the larger input Frobenius norm ($d=1$ for scalars). For matrices the test applies to eigenvalues of the Hermitian part of the difference. Only numerical null modes are removed when assembling a resolved bath. A numerical cancellation is not a bound on errors in the declared residues.

### Tracking a pole across samples

Near a simple zero of $G$, the inverse at a fixed frequency can vary strongly between samples. Track the zero and the residue together instead. In Python, `jackknife_bath_pole(make_spectrum, lower, upper, *bins)` calls `make_spectrum` on the paired means of independent bins to construct a `Spectrum` for the full sample and each deletion. The optional keyword `normalization_tolerance` defaults to `1e-10`. The `Jackknife` result gives the position and residue in that order, with their joint covariance.

Choose a fixed interval that isolates the same pole throughout. If any sample fills the gap, loses the zero or has an unresolved pole, the calculation raises an exception. Dropping such samples would condition the errors on the pole being detected.

## Matrix zeros and degenerate bath levels

With Eigen, `matrix_bath_poles(spectrum, gap=None, normalization_tolerance=1e-10)` takes a canonical fermionic `MatrixSpectrum` in an orthonormal basis and returns `MatrixPole` objects in increasing energy order. It scans all common gaps and isolated lines. Specifying `gap=(a,b)` in Python or `std::pair{a,b}` in C++ restricts the search to one open gap. Its endpoints may carry weight and are excluded from the result.

For a normalized $d\times d$ spectral measure $dA$, the matrix $G(x)$ is Hermitian in a gap and

$$
D(x)=-G'(x)=\int\frac{dA(E)}{(x-E)^2}
$$

is positive definite. Each ordered eigenvalue of $G$ decreases strictly. The increase in the number of negative eigenvalues counts all crossings with multiplicity, even when the determinant keeps its sign. At singular endpoints, count the diverging directions with their one-sided sign and test the finite part on the orthogonal complement.

Let the columns of $U$ form an orthonormal basis of $\ker G(x_0)$ of dimension $r$. The kernel block starts at $-(z-x_0)U^\dagger D(x_0)U$. Coupling to the remaining block enters its Schur complement only at second order. Thus the residue of $-G^{-1}$ is

$$
R=U\left[U^\dagger D(x_0)U\right]^{-1}U^\dagger .
$$

This positive semidefinite matrix has rank $r$. It is independent of the chosen null vectors and transforms as $R\mapsto V R V^\dagger$ under an orbital rotation $V$. For degenerate bath levels coupled by vectors $v_j$, it gives their sum $\sum_j v_jv_j^\dagger$. The individual vectors are not uniquely determined. As in the scalar case, assigning the whole residue to the bath requires a regular $\zeta$.

### A local pole and a zero at the same energy

An isolated line at $e$ can give a pole of $G$ in one orbital combination and a pole of $-G^{-1}$ in another. Let $W$ be the sum of all local weights at exactly $e$. With $t=z-e$, write

$$
G(e+t)=\frac{W}{t}+B-tD_{\mathrm{reg}}+O(t^2).
$$

Here $B$ and $D_{\mathrm{reg}}$ are $G(e)$ and $-G'(e)$ evaluated with that line omitted. Let $P$ project onto $\ker W$ and $W^+$ invert $W$ on its range and vanish on its kernel. The inverse of the divergent block starts at $tW^+$. Eliminating this block gives the Schur complement on $\ker W$:

$$
PBP-tP(D_{\mathrm{reg}}+BW^+B)P+O(t^2).
$$

Choose the columns of $U$ as an orthonormal basis for the vectors in $\ker W$ annihilated by $PBP$. If there are any, the residue of $-G^{-1}$ at $e$ is

$$
R=U\left[U^\dagger(D_{\mathrm{reg}}+BW^+B)U\right]^{-1}U^\dagger .
$$

The mixing term $BW^+B$ enters at **first** order. For example, take two impurity orbitals with hopping $0.3i$ and a single bath orbital coupled to the first by $0.4$, all at zero site energy. The scalar inverse of the first orbital alone includes both hoppings and gives $0.25$ for the residue of $-1/G_{00}$. The matrix calculation gives $R_{00}=0.16$, the bath coupling squared.

The full scan returns this pole once. A line touching or embedded in a continuum is outside the scope of the expansion. In particular, a zero at a band threshold cannot be identified as an isolated pole by this argument.

### Numerical resolution

The search requires Hermitian positive semidefinite densities and weights up to roundoff. It checks $\Vert M_0-I\Vert_2$ against `normalization_tolerance` and requires a nonsingular positive mass. It reports residues for the symmetrically normalized propagator $M_0^{-1/2}G M_0^{-1/2}$, leaving the input unchanged.

Near a discrete level the large eigenvalues of $W/t$ can obscure much smaller eigenvalues of $G$. Zeleno scales the divergent directions before adding the regular part. The transformation $G\mapsto T^\dagger G T$ with invertible $T$ preserves the number of negative eigenvalues. If $u$ is a zero mode of the transformed matrix, $Tu$ is a zero mode of $G$.

Zeleno bisects the crossings and tests for a common kernel by balancing its most positive and most negative eigenvalues. It repeats the test in the candidate subspace so that a large eigenvalue in another orbital does not hide a splitting. For a simple zero it refines the position using the projected Green function and recomputes the null vector. Projecting each spectral contribution before summing the derivative avoids cancellation from nearby levels in other channels.

Numerical rank uses a cutoff of $8d\epsilon$ times the Frobenius norm of the weight. The zero test uses $64d\epsilon$ times a sum of contribution norms in the tested subspace. At an isolated line the test applies to the regular part on $\ker W$. A zero within roundoff of the line can be reported at the line energy. Modes below the resolution can be lost or grouped. Numerical degeneracy alone does not establish a symmetry. An unresolved boundary sign or singular projected derivative raises an exception.

### Distinguishing two channels from two energies

In the [six-level example](../examples/matrix-poles/) the degenerate bath energy $0.17$ carries hopping columns $v_1=(0.12i,0.25)^T$ and $v_2=(-0.17,-0.19i)^T$. The observable residue is

$$
R=v_1v_1^\dagger+v_2v_2^\dagger
=\begin{pmatrix}
0.0433 & -0.0023i \\
0.0023i & 0.0986
\end{pmatrix}.
$$

Its trace is $0.1419$ and both eigenvalues are positive. As $z$ passes through the common energy the determinant of $G$ vanishes quadratically without a sign change. Rotating the bath columns by a unitary matrix leaves $R$ invariant. Splitting the energies instead changes $G$: each distinct pole now carries a rank-one residue. When studying an apparent splitting, compare the **summed** weight as well as the positions and individual ranks while refining the data.

If an independent self-energy calculation identifies $v_1v_1^\dagger$ as a local contribution, the surviving bath matrix has rank one and trace $0.065$. This interpretation differs from merely rotating the degenerate bath. It changes which degrees of freedom are included in $\Sigma$.
