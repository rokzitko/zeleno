"""Reproduce the two-site quench figure from the public example, in hopping units."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from zeleno import Quench, Transition

root = Path(__file__).resolve().parents[1]
q = Quench([Transition(*row) for row in np.loadtxt(root/"examples/quench/input.dat")])
omega = np.linspace(-2.5, 6.5, 2701)
fig, ax = plt.subplots(figsize=(7.1, 2.85), layout="constrained")
ax.axhline(0, color="0.35", lw=0.7)
for time, label, color in [(0, r"$t=0$", "#68788f"), (np.pi/4, r"$t=\pi/(4J)$", "#007354")]:
    g = q.at(time)
    a = np.array([-g(w+0.1j).imag/np.pi for w in omega])
    ax.plot(omega, a, lw=1.6, color=color, label=label)
    ax.fill_between(omega, a, 0, where=a<0, color="#ce622e", alpha=0.42)
ax.set(xlabel=r"$\omega/J$", ylabel=r"$J\,A(\omega,t)$", xlim=(omega[0], omega[-1]))
ax.spines[["top","right"]].set_visible(False)
ax.legend(loc="upper right", frameon=False, ncol=2)
fig.savefig(root/"docs/quench.png", dpi=210)
