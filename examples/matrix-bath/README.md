# A bath with two noncommuting orbital matrices

Install with Eigen and run `python example.py`. Two identical sites each have two orbitals.
The onsite matrix $h$ and hopping $t$ are Hermitian but do not commute.
The even and odd sectors have Hamiltonians $h+t$ and $h-t$. The program averages the two resolvents
and their hopping-weighted products, keeping the order of the factors.

Eliminating the second site in the site basis gives the independent reference
$\Delta(z)=t(zI-h)^{-1}t$. The last column tends to $\mathrm{Tr}\thinspace t^2=17/16$.
The diagnostic lines refer to the direct subtraction. At $\omega=10^{12}$ the matrix solve
is well conditioned but the subtraction loses the bath signal.
