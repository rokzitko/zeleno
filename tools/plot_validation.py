"""Reproduce the observable bounds, homogeneous DMFT and two-solver comparisons."""
import numpy as np
from plot_common import blue, curve, green, grey, orange, panels, points, reference, save
from zeleno import _references
from zeleno.validate import run


def bounds():
    fig, (a,b) = panels("Isolated line", "Occupation from Matsubara data")
    eta, zlo, zhi, n, lo, hi = reference("spectral-bounds")
    occ = .4/(1+np.exp(-4))+.6/(1+np.exp(8))
    for ax,x,l,r,target,c in [(a,eta,zlo,zhi,2/3,green),(b,n,lo,hi,occ,blue)]:
        ax.axhline(target,color=grey,lw=1.5)
        ax.fill_between(x,l,r,color=c,alpha=.17)
        ax.vlines(x,l,r,color=c,lw=1.3)
        points(ax,x,l,c)
        points(ax,x,r,c)
        ax.set(xscale="log")
        ax.set_xticks(x,[f"{p:g}" for p in x])
        ax.minorticks_off()
    a.set(xlabel=r"$\eta$ (eV)",ylabel="Pole weight")
    b.set(xlabel=r"Positive frequencies $N$",ylabel="Occupation per spin")
    save(fig,"spectral-bounds")


def dmft():
    fig, (a,b) = panels("Local propagator", "Apparent self-energy residue")
    u, h, g, r, _ = reference("falicov-kimball")
    x = np.geomspace(1e-5,.25,160)
    for v,c in [(.6,blue),(1.,green),(1.4,orange)]:
        y,s = np.array([_references.falicov_kimball(v,1j*w) for w in x]).T
        curve(a,x,-y.imag,c,fr"$U={v:g}$")
        curve(b,x,-x*s.imag,c)
        points(a,h[u==v],g[u==v],c)
        points(b,h[u==v],r[u==v],c)
    a.set(ylabel=r"$-\mathrm{Im}\,G(i\eta)$")
    b.set(ylabel=r"$-\eta\,\mathrm{Im}\,\Sigma(i\eta)$")
    a.legend(loc="lower right")
    for ax in (a,b):
        ax.set(xscale="log",yscale="log",xlabel=r"$\eta$")
    save(fig,"falicov-kimball")


def solvers():
    fig, (a,b) = panels("Interacting Anderson impurity", "Difference between solvers")
    d = run()["solvers"]
    x, nrg, ct, err = [np.array(d[k]) for k in ("omega","nrg","cthyb","stderr")]
    curve(a,x,nrg,green,"NRG")
    a.errorbar(x,ct,err,fmt="o",color=orange,ms=4,capsize=3,label="CT-HYB")
    a.set(ylabel=r"$-\mathrm{Im}\,G(i\omega_n)$")
    a.legend()
    b.axhline(0,color=grey,lw=1)
    b.errorbar(x,ct-nrg,err,fmt="o",color=blue,ms=5,capsize=4,lw=1.5)
    b.set(ylabel=r"$-\mathrm{Im}\,(G_{\mathrm{CT}}-G_{\mathrm{NRG}})$")
    for ax in (a,b):
        ax.set(xlabel=r"$\omega_n$",xlim=(0,.395))
    save(fig,"solver-comparison")


bounds()
dmft()
solvers()
