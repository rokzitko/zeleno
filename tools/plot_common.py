"""Shared style and data for the spectral figures and worked calculations."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]
figures = root/"docs/figures"
figures.mkdir(exist_ok=True)
ink, green, orange = "#153149", "#007962", "#ce4b1b"
blue, violet, grey = "#046ba4", "#8443a5", "#617886"
plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                     "axes.edgecolor": "#92a9b5", "xtick.color": ink, "ytick.color": ink,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlecolor": ink})
spectrum = LinearSegmentedColormap.from_list("spectrum", [
    "#071023", "#192057", "#38429a", "#097f9c", "#11c3a9", "#a9e769", "#ffe072", "#fffdeb"])
signed = LinearSegmentedColormap.from_list("signed", [
    "#ffca62", "#e34856", "#832e69", "#0b1930", "#2554a3", "#00afbc", "#b9fbd2"])


def save(fig, name):
    fig.savefig(figures/f"{name}.png", dpi=250, facecolor=fig.get_facecolor())
    plt.close(fig)


def inputs(name):
    return np.loadtxt(root/f"examples/{name}/input.dat").T


def reference(name):
    return np.loadtxt(root/f"examples/{name}/reference.dat").T


def panels(*titles, height=2.75, ratios=None):
    plt.rcParams.update({"legend.frameon": False, "legend.fontsize": 9, "legend.handlelength": 2})
    fig, axes = plt.subplots(1, len(titles), figsize=(8.4, height),
                             width_ratios=ratios, layout="constrained")
    fig.get_layout_engine().set(w_pad=.08, h_pad=.07)
    for ax, title in zip(axes, titles):
        ax.set_title(title, fontsize=11, pad=8)
        ax.grid(axis="y", color="#dce8ee", lw=.65)
        ax.set_axisbelow(True)
        ax.margins(x=.025)
    return fig, axes


def curve(ax, x, y, color=green, label=None, style="-", fill=False):
    if fill:
        ax.fill_between(x, y, color=color, alpha=.19)
    ax.plot(x, y, style, color=color, lw=2, label=label)


def points(ax, x, y, color=green, label=None, marker="o"):
    ax.scatter(x, y, s=38, marker=marker, edgecolor="white", lw=.8, color=color,
               label=label, zorder=4)


def pole(ax, x, height, text, color=orange):
    """Arrow length is schematic. The label gives the integrated weight."""
    ax.annotate("", (x,height), (x,0), arrowprops=dict(arrowstyle="-|>", color=color,
                lw=2.2, mutation_scale=14, shrinkA=0, shrinkB=0))
    ax.annotate(text, (x,height), xytext=(0,4 if height > 0 else -4), textcoords="offset points",
                color=color, ha="center", va="bottom" if height > 0 else "top", weight="bold")


def field(ax, x, y, data, label, cmap=spectrum, **kwargs):
    """Plot samples on a uniform grid with the outer pixels centered on the endpoints."""
    dx, dy = (x[1]-x[0])/2, (y[1]-y[0])/2
    ax.grid(False)
    im = ax.imshow(data, extent=(x[0]-dx,x[-1]+dx,y[0]-dy,y[-1]+dy), cmap=cmap,
                   origin="lower", aspect="auto", interpolation="nearest", **kwargs)
    cb = ax.figure.colorbar(im, ax=ax, pad=.025, fraction=.05)
    cb.outline.set_visible(False)
    cb.set_label(label)
    return cb


def sites(ax, positions, labels, links):
    """Schematic of a finite Hamiltonian. Links give h_ij in the indicated order."""
    ax.set(xlim=(0,1), ylim=(0,1))
    ax.axis("off")
    for i,j,text in links:
        x,y = np.array([positions[i],positions[j]]).T
        ax.plot(x,y,color=grey,lw=2.5)
        ax.text(x.mean(),y.mean(),text,ha="center",va="center",
                bbox=dict(fc="white",ec="none",pad=2))
    for (x,y),(text,color) in zip(positions,labels):
        ax.scatter(x,y,s=1050,color=color,zorder=3)
        ax.text(x,y,text,color="white",weight="bold",ha="center",va="center",zorder=4)
