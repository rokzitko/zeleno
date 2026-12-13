"""Reproduce the introductory figures from the independent reference curves."""
import argparse
import numpy as np
from plot_common import (blue, curve, green, grey, inputs, orange, panels,
                         plt, points, reference, save)

# Directory: (abscissa, ordinate, {column number: legend})
curves = {
    "read-spectrum": ("T", "Occupation per spin", {1: "n"}),
    "resonant-level": (r"$\omega$", "Inverse energy", {1:"A", 2:"Re G", 3:"Im G"}),
    "retarded": (r"$\omega$", "Inverse energy", {1:"A", 2:r"Re $G^R$", 3:r"Im $G^R$"}),
    "kk-grid": (r"$\omega$", "Re G minus exact", {3:"Cut at 1", 4:"Cut at 4"}),
    "density-iw": (r"$\omega_n$", "Inverse energy", {1:"Re G", 2:"Im G"}),
    "density-tau": (r"$\tau/\beta$", r"$G(\tau)$", {1:r"$\beta=4$", 2:r"$\beta=16$"}),
    "iw-roundtrip": (r"$\tau$", r"$G(\tau)$", {1:"Moment subtraction", 2:"Raw sum"}),
    "dyson-grid": (r"$\omega_n$", r"$\log_{10}\kappa$", {2:"log10 cancellation"}),
    "broaden-lines": (r"$\omega$", "Spectral density", {1:"Gaussian", 2:"Lorentzian", 3:"Log Gaussian"}),
    "nrg-observables": (r"$\omega$", "Spectral density", {1:"Single twist", 2:"Four twists"}),
    "bethe-step": (r"$\omega_n$", "Imaginary part", {1:"Local G", 2:"Bath", 3:"Weiss G"}),
    "matrix-orbitals": (r"$\omega$", "Spectral density", {1:r"$A_{00}$", 2:r"$A_{11}$", 3:r"Im $A_{01}$"}),
    "oscillator": (r"$\tau$", r"$D(\tau)$", {1:"Oscillator", 2:"With static weight"}),
    "measured-sigma": ("Window half-width", "Quasiparticle weight", {1:"Linear", 2:"Cubic"}),
}
paired = {
    "read-spectrum": ("Occupied density at $T=1/8$", "Thermal occupation"),
    "resonant-level": ("Impurity DOS", "Retarded propagator"),
    "retarded": ("Asymmetric band", "Retarded propagator"),
    "kk-grid": ("Input absorption", "Dispersion error"),
    "density-iw": ("Matsubara samples", "High-frequency moments"),
    "dyson-grid": ("Digits at risk", "Residual from rounded input"),
    "broaden-lines": ("Discrete transitions", "Broadened spectrum"),
    "matrix-orbitals": ("Level repulsion", "Spectral matrix"),
}


def pair(name,data):
    fig,(a,b) = panels(*paired[name])
    w = data[0]
    if name=="read-spectrum":
        e,y = inputs(name)
        grid = np.linspace(e[0],e[-1],601)
        curve(a,e,y,grey,"$A$","--")
        curve(a,grid,np.interp(grid,e,y)/(1+np.exp(8*grid)),green,"$f A$",fill=True)
        a.set(xlabel="$E$",ylabel="Inverse energy",ylim=(0,.74))
        a.legend()
        points(b,.125,np.interp(.125,w,data[1]),orange)
    elif name in ("resonant-level","retarded"):
        curve(a,w,data[1],green,fill=True)
        a.set(xlabel=r"$\omega$",ylabel=r"$A(\omega)$",ylim=(0,1.1*max(data[1])))
        b.axhline(0,color=grey,lw=.8)
        if name=="resonant-level":
            level,width = inputs(name)
            a.hlines(.5/(np.pi*width),level-width,level+width,color=orange,lw=2.3)
            a.fill_between(w,data[1],where=w<=0,color=blue,alpha=.55)
        else:
            a.set_ylim(bottom=-.04)
            points(a,*inputs(name))
            points(b,0,np.interp(0,w,data[2]),orange)
    elif name=="kk-grid":
        e,im = inputs(name)
        a.axvspan(-1,1,color=green,alpha=.14)
        curve(a,e,-im,blue)
        a.set(xlabel="$E$",ylabel=r"$-\mathrm{Im}\,G^R$")
        points(b,w[[0,-1]],data[3,[0,-1]])
    elif name=="density-iw":
        a,b = b,a
        curve(a,w,data[3],orange,r"$-\omega_n\,\mathrm{Im}\,G$")
        curve(a,w,-w*w*data[1],green,r"$-\omega_n^2\,\mathrm{Re}\,G$")
        for value in (1,.5):
            a.axhline(value,color=grey,ls=":",lw=1)
        a.set(xlabel=r"$\omega_n$",ylabel="Scaled components")
        a.legend(loc="lower right")
    elif name=="dyson-grid":
        a,b = b,a
        b.axhline(8,color=orange,ls="--")
        b.set_xscale("log")
        keep = data[3]!=0
        points(a,w[keep],abs(data[3,keep]),blue)
        a.set(xscale="log",yscale="log",xlabel=r"$\omega_n$",ylabel=r"$|1+\omega_n\,\mathrm{Im}\,\Sigma|$")
    elif name=="broaden-lines":
        e,p = inputs(name)
        a.vlines(e,0,p,lw=2.5,color=green)
        points(a,e,p)
        a.set(xlabel="$E$",ylabel="Integrated weight",ylim=(0,.4),xlim=(-1,.8))
        b.set_xlim(-1.35,1.35)
    elif name=="matrix-orbitals":
        l,r,v,_ = inputs(name)
        x = np.linspace(0,.6,201)
        for sign,color in [(-1,green),(1,orange)]:
            y = (l+r)/2+sign*np.hypot((l-r)/2,x)
            curve(a,x,y,color)
            points(a,v,(l+r)/2+sign*np.hypot((l-r)/2,v),color)
        a.set(xlabel=r"$|V_{01}|$",ylabel="Eigenenergy")
    return fig,b


parser = argparse.ArgumentParser()
parser.add_argument("names", nargs="*")
for name in parser.parse_args().names or curves:
    x, y, labels = curves[name]
    data = reference(name)
    if name in paired:
        fig,ax = pair(name,data)
    else:
        fig,ax = plt.subplots(figsize=(7.1,2.65),layout="constrained")
        ax.grid(axis="y",color="#dce8ee",lw=.65)
        ax.set_axisbelow(True)
    for (column,label),color,style in zip(labels.items(),[green,orange,blue],["-","--","-."],strict=False):
        if name in ("resonant-level","retarded") and column==1:
            continue
        region = slice(1,-1) if name=="kk-grid" and column==3 else slice(None)
        ax.plot(data[0,region],data[column,region],style,color=color,lw=1.9,label=label,
                marker="o" if data.shape[1]<20 or name=="density-iw" else None,ms=3)
    ax.set(xlabel=x, ylabel=y)
    if len(labels) > 1:
        ax.legend(frameon=False,fontsize=9,ncol=1 if name in paired else 2)
    save(fig,name)
