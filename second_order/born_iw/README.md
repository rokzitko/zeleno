# Self-consistent second Born on the Matsubara axis

What changes when the internal lines of the second-order diagram are dressed? At half filling the Hartree term is fixed by symmetry, so any change in the dynamic self-energy comes entirely from the change in the internal propagators.

![Matsubara propagator, dynamic self-energy and convergence of the two second-Born solutions](result.png)

The dots mark the first nine positive frequencies. The last panel shows the residual **before** mixing; the dotted line is the stopping threshold. The two convergence histories nearly coincide.

## Theory

For the [spin-degenerate impurity](../README.md#model-and-conventions), retain the Hartree diagram and the second-order skeleton diagram. All three internal propagators are the interacting $G$. On the fermionic mesh $\omega_j=(2j+1)\pi/\beta$ solve

$$
G(i\omega_j)=[i\omega_j-\epsilon_d-\Delta(i\omega_j)-\Sigma(i\omega_j)]^{-1},
\qquad n=-G(\beta^-),
$$

$$
\Sigma(i\omega_j)=Un+U^2\int_0^\beta e^{i\omega_j\tau}
G(\tau)^2G(\beta-\tau)\thinspace d\tau .
$$

Here $n$ denotes the occupation per spin. Antiperiodicity gives $G(\beta-\tau)=-G(-\tau)$. Iteration sums repeated self-energy insertions to higher orders, while the skeleton expansion is truncated at second order. The bath $\Delta$ is held fixed.

### Iteration

Start from the self-consistent Hartree shift. Let $h_k=\Sigma_k(\infty)$ and let $F_k$ be the right-hand side of the self-energy equation evaluated on $G_k$. To get $G_k(\tau)$ and $n_k$, restore the terms $1/z+(\epsilon_d+h_k)/z^2$ in the inverse transform. Transform only the time-dependent product back to frequency space, and add $U n_k$ separately.

$$
r_k=\max\left(\left|U n_k-h_k\right|,\ \max_j\left|F_k(i\omega_j)-\Sigma_k(i\omega_j)\right|\right).
$$

Return the current Dyson pair if $r_k\leq10^{-9}$. Otherwise update $\Sigma_{k+1}=(1-\alpha)\Sigma_k+\alpha F_k$ and mix the static term with the same $\alpha=0.4$. Measuring the unmixed residual prevents small $\alpha$ from producing a false convergence signal. Failure to converge in 150 steps raises an error. The optional `born` arguments are `mixing`, `tol` (in energy units) and `max_iter`.

## Example

From `second_order/born_iw/`, after [installing Zeleno](../README.md#run-and-reuse):

```sh
mkdir -p build
c++ -O3 -std=c++20 -I../../include example.cpp -o build/born
./build/born > build/cpp.dat
python example.py > build/python.dat
python plot.py
```

In [input.dat](input.dat) the columns are $D,V,U,\epsilon_d,\beta,N,N_\tau$. The [C++](example.cpp) and [Python](example.py) programs call `born(axis, ed, U)` with a semicircular bath, $D=1$, $V=0.25$, $U=0.5$ and $\beta=64$. The mesh has $N=256$ positive frequencies, their negative partners and $N_\tau=1024$ time panels. The last [output column](../README.md#run-and-reuse) is $\epsilon_d+h_k$.

## Results

At the first positive frequency, $\omega_0=\pi/64$ ([reference data](reference.dat)):

| $\epsilon_d$ | $n$ | $\mathrm{Re}\thinspace G(i\omega_0)$ | $-\mathrm{Im}\thinspace G(i\omega_0)$ | $-\mathrm{Im}\thinspace\Sigma(i\omega_0)$ | Steps |
|---:|---:|---:|---:|---:|---:|
| −0.250 | 0.500000 | 0 | 5.098495 | 0.028034 | 33 |
| −0.125 | 0.388663 | −1.164014 | 4.897056 | 0.025182 | 33 |

At symmetry the first iteration evaluates the [SOPT](../sopt_iw/) diagram, with $-\mathrm{Im}\thinspace\Sigma(i\omega_0)=0.043594$. Self-consistency reduces this value to $0.028034$ while preserving the $U^2/(4z)$ tail of the dynamic self-energy. The asymmetric occupation differs from the [real-axis value](../born_real/) by $2.09\times10^{-6}$. Mesh errors remain even after the iteration has converged.
