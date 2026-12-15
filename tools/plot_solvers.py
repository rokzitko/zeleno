"""Analytic checks for the spectral tools used in solver calculations."""
import numpy as np
from plot_common import blue, curve, green, grey, inputs, orange, panels, points, pole, reference, save


def atomic():
    fig, (a, b) = panels("Double occupancy", "Static particle-hole bubble")
    u = inputs("atomic-response")[0,0]
    beta, _, d, bubble, _ = reference("atomic-response")
    x = np.linspace(0,13,400)
    p = 1/(1+np.exp(x*u/2))
    curve(a, x, p/2)
    points(a, beta, d)
    a.set(yscale="log", xlabel=r"$\beta$", ylabel=r"$D$")
    equal, different = x*p*(1-p)/2, (1-2*p)/(2*u)
    curve(b, x, equal, orange, "Equal energies", "--")
    curve(b, x, different, blue, "Different energies", ":")
    curve(b, x, equal+different, green, "Total")
    points(b, beta, bubble)
    b.set(xlabel=r"$\beta$", ylabel=r"$\chi_0(0)$", ylim=(-.01,.34))
    b.legend(loc="center right")
    save(fig, "atomic-response")


def bath():
    fig, (a, b) = panels("Discrete bath", "Local resolvent")
    d, lam, n = inputs("bath-chain")[:,-1]
    edge = np.r_[0,d*lam**(-np.arange(int(n),-1,-1))]
    e, w = (edge[1:]+edge[:-1])/2, np.diff(edge)/(2*d)
    for sign in (-1,1):
        a.vlines(sign*e, 0, w, color=green, lw=2)
        points(a, sign*e, w)
        a.vlines(sign*edge, 0, .28, color=grey, lw=.7, ls=":")
    a.set(xlabel=r"$E$", ylabel="Residue", ylim=(0,.28))
    x = np.geomspace(.04,4,300)
    g = (2*w*x[:,None]/(x[:,None]**2+e**2)).sum(axis=1)
    curve(b, x, g, green, "Star / full chain")
    curve(b, x, x/(x*x+2*w@e**2), blue, "Truncated chain")
    curve(b, x, x/(x*x+d*d/3), orange, "Gaussian rule", "--")
    b.set(xscale="log", xlabel=r"$\omega$", ylabel=r"$-\mathrm{Im}\,G(i\omega)$",
          ylim=(0,2.1))
    b.legend(loc="upper right")
    save(fig, "bath-chain")


def orbital():
    fig, (a, b) = panels("Off-diagonal spectrum", "Orbital coherence")
    a.axhline(0, color=grey, lw=.9)
    pole(a, -1, -.5, r"$-1/2$", blue)
    pole(a, 1, .5, r"$+1/2$", green)
    a.set(xlim=(-1.5,1.5), ylim=(-.69,.69), xticks=[-1,0,1], xlabel=r"$E$",
          ylabel=r"Imaginary part of residue $w_{01}$")
    lo, hi, beta = inputs("matrix-lehmann")
    y = reference("matrix-lehmann")[-1]
    x = np.linspace(0,9,300)
    for k, color in [(0,green),(-1,orange)]:
        p, q = lo[k], hi[k]
        f = lambda e: 1/(1+np.exp(x*e))
        curve(b, x, (f(q)-f(p))/2, color, rf"$a={p:g},\ b={q:g}$")
        use = (lo == p) & (hi == q)
        points(b, beta[use], y[use], color)
    b.set(xlabel=r"$\beta$", ylabel=r"$\mathrm{Im}\, n_{01}$", ylim=(-.54,.02))
    b.legend(loc="center right")
    save(fig, "matrix-lehmann")


atomic()
bath()
orbital()
