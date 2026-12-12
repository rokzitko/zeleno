# Tracking a bath pole across independent bins

Run `python example.py`. Each row gives paired estimates of the lower line weight $p$
and the center $m$ of a dimer spectrum. In units of half the level splitting,

$$
G(z)=\frac{p}{z-m+1}+\frac{1-p}{z-m-1}.
$$

The local level is the first moment $m+1-2p$. Eliminating the other site gives
one bath pole at $x=m+2p-1$ with residue $R=4p(1-p)$.
The program tracks this pole in $(-0.5,0.5)$, first at the full means and then
with each row omitted. The reference uses the analytic formulas for every pair of means.
The negative covariance reflects the decrease of $R$ with increasing $p$ near the measured mean.
