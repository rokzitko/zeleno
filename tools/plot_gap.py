"""Reproduce the spectral-threshold and thermal-midpoint comparison in bandwidth units."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from zeleno import Spectrum

root = Path(__file__).resolve().parents[1]
x, hard, soft = np.loadtxt(root/"examples/gap-test/input.dat").T
beta = np.geomspace(4, 64, 121)
fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.85), layout="constrained")
for y, label, color, style in [(hard, "Hard gap", "#007354", "-"),
                                (soft, "Pseudogap", "#ce622e", "--")]:
    s = Spectrum(x, y)
    mid = [-u*s.imaginary_time(u/2, u, atol=1e-15).real/np.pi for u in beta]
    a.plot(x, y, style, color=color, label=label, lw=1.8)
    b.semilogy(beta, mid, style, color=color, lw=1.8)
a.set(xlabel=r"$E/D$", ylabel=r"$D\,A(E)$", xlim=(-1,1), ylim=(-.06,2.1))
a.legend(frameon=False, loc="upper center", fontsize=9)
b.set(xlabel=r"$\beta D$", ylabel=r"$-\beta D\,G(\beta/2)/\pi$", xlim=(4,64),
      xticks=[4,16,32,48,64], ylim=(1e-8,1))
for ax in (a, b):
    ax.spines[["top","right"]].set_visible(False)
fig.savefig(root/"docs/gap.png", dpi=210)
