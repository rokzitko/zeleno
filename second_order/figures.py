"""Reproduce the six case figures and the comparison using the Python solvers."""
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

import aim
import demo

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent/"tools"))
from plot_common import blue, curve, green, grey, orange, panels, plt, points


def save(fig, path):
    fig.savefig(path, dpi=250, facecolor="white")
    plt.close(fig)


def frequencies(ax):
    ax.set_xscale("log")
    ax.set_xticks([.05, .2, 1, 4], ["0.05", "0.2", "1", "4"])
    ax.set_xlabel(r"$\omega_n$")


def legend(ax):
    ax.legend(loc="upper center", ncol=2, columnspacing=.9, handlelength=1.3, handletextpad=.4)


def diagnostic(ax, method, iw, cases):
    row, result = cases[1]
    D, V, U, ed, beta, mesh, size = row
    if method == "born":
        for (_, r), color, style in zip(cases, (green, orange), ("-", "--")):
            curve(ax, np.arange(1, len(r.residuals)+1), r.residuals, color, style=style)
        ax.axhline(1e-9, color=grey, lw=1, ls=":")
        ax.set(yscale="log", xlabel="Iteration", ylabel="Unmixed residual")
        return
    axis = (demo.matsubara if iw else demo.real_axis)(D, V, beta, mesh, size)
    if method == "ipt":
        bare = axis.bare(ed)
        levels = np.linspace(result.level-.04, result.level+.04, 21)
        trials = [aim._ipt_trial(axis, bare, ed, U, (e-ed)/U)[1] for e in levels]
        curve(ax, levels, [r.n_ref for r in trials], blue, r"$n_0$", "--")
        curve(ax, levels, [r.n for r in trials], orange, r"$n$")
        points(ax, result.level, result.n, green)
        ax.set(xlabel=r"Auxiliary level $\epsilon_0$", ylabel="Occupation per spin")
        ax.margins(y=.18)
        legend(ax)
        return
    w = axis.omega
    ref = axis.bare(result.level).values
    g = result.g.values
    if iw:
        j = (w > 0) & (w < 4)
        curve(ax, w[j], ref[j].real, blue, "Hartree", "--")
        curve(ax, w[j], g[j].real, orange, "SOPT")
        frequencies(ax)
        ax.set(ylabel=r"$\mathrm{Re}\,G(i\omega_n)$", ylim=(-1.9, .45))
    else:
        curve(ax, w, -ref.imag/np.pi, blue, "Hartree", "--")
        curve(ax, w, -g.imag/np.pi, orange, "SOPT")
        ax.set(xlim=(-.4, .4), ylim=(0, 3.2), xlabel=r"$\omega$", ylabel=r"$A(\omega)$")
    legend(ax)


def plot_case(path, solve):
    directory = Path(path).resolve().parent
    method, domain = directory.name.split("_")
    iw = domain == "iw"
    cases = list(demo.cases(path, solve))
    title = {"sopt": "Asymmetric level", "ipt": "Occupation matching", "born": "Self-consistency"}
    fig, (a, b, c) = panels("Impurity propagator" if iw else "Impurity spectrum",
                            "Self-energy" if iw else "Self-energy damping", title[method], height=2.9)
    for (row, r), color, style in zip(cases, (green, orange), ("-", "--"), strict=True):
        w = r.g.omega
        j = (w > 0) & (w < 4) if iw else abs(w) <= .8
        label = rf"$\epsilon_d={row[3]:g}$"
        y = -r.g.values[j].imag/(1 if iw else np.pi)
        s = -r.sigma.values[j].imag
        curve(a, w[j], y, color, label, style)
        curve(b, w[j], s, color, style=style)
        if iw:
            for ax, values in ((a, y), (b, s)):
                ax.scatter(w[j][:9], values[:9], color=color, s=12, zorder=3)
    if iw:
        frequencies(a)
        frequencies(b)
        a.set(ylabel=r"$-\mathrm{Im}\,G(i\omega_n)$", ylim=(0, 6.6))
        b.set(ylabel=r"$-\mathrm{Im}\,\Sigma(i\omega_n)$", ylim=(0, .105))
    else:
        a.set(xlabel=r"$\omega$", ylabel=r"$A(\omega)$", ylim=(0, 3.2))
        b.set(xlabel=r"$\omega$", ylabel=r"$-\mathrm{Im}\,\Sigma^R(\omega)$", ylim=(0, .21))
    legend(a)
    diagnostic(c, method, iw, cases)
    save(fig, directory/"result.png")
    return cases[1]


def comparison(data):
    fig, (a, b, c) = panels("Asymmetric impurity", "Propagator on both axes",
                            "Cross-axis difference", height=2.9)
    for method, color, style in (("sopt", green, "-"), ("ipt", blue, "--"), ("born", orange, "-.")):
        row, iw = data[method+"_iw"]
        other, real = data[method+"_real"]
        np.testing.assert_array_equal(row[:5], other[:5])
        freq = real.g.omega
        curve(a, freq, -real.g.values.imag/np.pi, color, method.upper() if method != "born" else "Born", style)
        j = (iw.g.omega > 0) & (iw.g.omega < 4)
        w = iw.g.omega[j]
        g = iw.g.values[j]
        spectral = real.g.spectral_density()(1j*w)
        curve(b, w, g.real, color, style=style)
        b.scatter(w[:10], spectral[:10].real, s=28, facecolor="white", edgecolor=color, zorder=3)
        curve(c, w, abs(g-spectral), color, style=style)
    a.set(xlim=(-.45, .45), ylim=(0, 2.8), xlabel=r"$\omega$", ylabel=r"$A(\omega)$")
    a.legend(loc="upper left")
    frequencies(b)
    frequencies(c)
    b.set_ylabel(r"$\mathrm{Re}\,G(i\omega_n)$")
    c.set(yscale="log", ylabel=r"$|G(i\omega_n)-G_A(i\omega_n)|$")
    save(fig, root/"comparison.png")


if __name__ == "__main__":
    results = {}
    for name in ("sopt_iw", "sopt_real", "ipt_iw", "ipt_real", "born_iw", "born_real"):
        example = import_module(name+".example")
        results[name] = plot_case(example.__file__, example.solve)
    comparison(results)
