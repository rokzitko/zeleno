"""Green function algebra and one-step DMFT examples; analytic reference curves."""
import numpy as np
from plot_common import blue, curve, green, grey, inputs, orange, panels, points, pole, reference, save


def dimer():
    fig, (a, b, c) = panels("Local spectrum", "Zero of the propagator", "Inverse spectrum")
    e, w = reference("gf-algebra")
    for ax in (a, b, c):
        ax.axhline(0, color=grey, lw=.9)
        ax.set(xlim=(-1.5, 1.5), xticks=[-1, 0, .5, 1], xlabel=r"Energy $E$")
    for x, y in zip(e[:2], w[:2]):
        pole(a, x, y, f"{y:.2f}", green)
    a.set(ylim=(-.06, 1), ylabel="Residue")
    b.axvline(.5, color=grey, ls=":", lw=1)
    for l, r in [(-1.5, -1.001), (-.999, .999), (1.001, 1.5)]:
        x = np.linspace(l, r, 500)
        curve(b, x, (x-.5)/(x*x-1), green)
    points(b, [.5], [0], orange)
    b.set(ylim=(-3, 3), ylabel=r"$G(E)$")
    pole(c, .5, -.75, r"$-0.75$")
    c.set(ylim=(-1, .06), ylabel="Residue")
    save(fig, "gf-algebra")


def lattice():
    fig, (a, b, c) = panels("Bare lattice DOS", "Local propagator", "Hybridization")
    w, gr, gi, dr, di, _ = reference("lattice-dmft")
    x = np.linspace(.035, 3.1, 400)
    q = .25+1j*(x+.16/x)
    g = np.zeros_like(q)
    for l, r, y in inputs("lattice-dmft").T:
        curve(a, [l, l, r, r], [0, y, y, 0], fill=True)
        g += y*(np.log(q-l)-np.log(q-r))
    a.set(xlim=(-2.2, 1.2), ylim=(0, .62), xlabel=r"$E$", ylabel=r"$\rho(E)$")
    for ax, f, u, v in [(b, g, gr, gi), (c, q+.5-1/g, dr, di)]:
        curve(ax, x, f.real, blue, "Re")
        curve(ax, x, f.imag, orange, "Im")
        points(ax, w, u, blue)
        points(ax, w, v, orange)
        ax.set(xlabel=r"$\omega_n$", ylim=(-.82, .78))
        ax.legend(ncol=2, loc="upper right")
    save(fig, "lattice-dmft")


def orbitals():
    fig, (a, b) = panels("Local and Weiss propagators", "Off-diagonal hybridization")
    w, g, re, im, g0 = reference("matrix-dmft")
    x = np.geomspace(.1, 5, 400)
    h = np.array([[.25, .1], [.1, -.25]])
    t = np.diag([.5, -.25])
    bare = 1j*x[:, None, None]*np.eye(2)-h
    q = bare-np.diag([.25, 0])/(1j*x[:, None, None])
    d = t@np.linalg.inv(q)@t
    for ax, y, ys, color, label in [
        (a, np.linalg.inv(q-d)[:, 0, 0].imag, g, green, r"Im $G_{00}$"),
        (a, np.linalg.inv(bare-d)[:, 0, 0].imag, g0, blue, r"Im $\mathcal{G}_{0,00}$"),
        (b, d[:, 0, 1].real, re, blue, r"Re $\Delta_{01}$"),
        (b, d[:, 0, 1].imag, im, orange, r"Im $\Delta_{01}$"),
    ]:
        curve(ax, x, y, color, label)
        points(ax, w, ys, color)
    for ax in (a, b):
        ax.set(xscale="log", xlabel=r"$\omega$")
        ax.legend(loc="lower right" if ax == a else "upper right")
    save(fig, "matrix-dmft")


if __name__ == "__main__":
    dimer()
    lattice()
    orbitals()
