"""Reproduce the introductory figures from the independent reference curves."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]
(root/"docs/figures").mkdir(exist_ok=True)
# Directory: (abscissa, ordinate, {column number: legend})
curves = {
    "read-spectrum": ("T", "Occupation per spin", {1: "n"}),
    "resonant-level": (r"$\omega$", "Inverse energy", {1:"A", 2:"Re G", 3:"Im G"}),
    "retarded": (r"$\omega$", "Inverse energy", {1:"A", 2:r"Re $G^R$", 3:r"Im $G^R$"}),
    "kk-grid": (r"$\omega$", "Re G minus exact", {3:"Cut at 1", 4:"Cut at 4"}),
    "density-iw": (r"$\omega_n$", "Inverse energy", {1:"Re G", 2:"Im G"}),
    "density-tau": (r"$\tau/\beta$", r"$G(\tau)$", {1:r"$\beta=4$", 2:r"$\beta=16$"}),
    "iw-roundtrip": (r"$\tau$", r"$G(\tau)$", {1:"Moment subtraction", 2:"Raw sum"}),
    "dyson-grid": (r"$\omega_n$", "Lost decimal digits (estimate)", {2:"log10 cancellation"}),
    "broaden-lines": (r"$\omega$", "Spectral density", {1:"Gaussian", 2:"Lorentzian", 3:"Log Gaussian"}),
    "nrg-observables": (r"$\omega$", "Spectral density", {1:"Single twist", 2:"Four twists"}),
    "bethe-step": (r"$\omega_n$", "Imaginary part", {1:"Local G", 2:"Bath", 3:"Weiss G"}),
    "matrix-orbitals": (r"$\omega$", "Spectral density", {1:r"$A_{00}$", 2:r"$A_{11}$", 3:r"Im $A_{01}$"}),
    "oscillator": (r"$\tau$", r"$D(\tau)$", {1:"Oscillator", 2:"With static weight"}),
    "measured-sigma": ("Window half-width", "Quasiparticle weight", {1:"Linear", 2:"Cubic"}),
}
parser = argparse.ArgumentParser()
parser.add_argument("names", nargs="*")
for name in parser.parse_args().names or curves:
    x, y, labels = curves[name]
    data = np.loadtxt(root/f"examples/{name}/reference.dat").T
    fig, ax = plt.subplots(figsize=(6.1, 2.6), layout="constrained")
    for (column,label), color, style in zip(labels.items(), ["#007354","#ce622e","#40519c","#852955"],
                                           ["-","--","-.",":"], strict=False):
        ax.plot(data[0], data[column], style, color=color, lw=1.8, label=label,
                marker="o" if data.shape[1] < 20 else None, ms=3)
    ax.spines[["top","right"]].set_visible(False)
    ax.set(xlabel=x, ylabel=y)
    if name == "dyson-grid":
        ax.set_xscale("log")
    if len(labels) > 1:
        ax.legend(frameon=False, fontsize=9, ncol=2)
    fig.savefig(root/f"docs/figures/{name}.png", dpi=180)
    plt.close(fig)
