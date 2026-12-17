"""Numerical resolution, spectral reconstruction and correlated statistics."""
import numpy as np
import zeleno as z
from plot_common import (blue, curve, field, green, grey, ink, inputs, orange,
                         panels, points, reference, save, signed, violet)


def reconstruction():
    fig,(a,b) = panels("Positivity and two sum rules", "Redistribution of weight")
    x,w,err = inputs("reconstruction")
    _,fit,change = reference("reconstruction")
    a.axhline(0,color=ink,lw=.8)
    a.errorbar(x,w,yerr=err,fmt="o",color=blue,capsize=4,label="Measured")
    points(a,x,fit,orange,"Fitted","D")
    a.set(xlabel="$E$",ylabel="Line weight",xticks=x,xlim=(-1.14,1.14))
    a.legend(loc="upper center")
    b.bar(x,change,.27,color=[green,green,orange,green,green])
    b.set(xlabel="$E$",xticks=x,ylabel=r"$(w'_j-w_j)/\sigma_j$",ylim=(0,3.3))
    save(fig,"reconstruction")


def spectral_fit():
    fig,(a,b) = panels("Fixed transition energies", "Imaginary-axis damping")
    y,_,im,sd = inputs("spectral-fit")
    x = np.array([-1,0,1])
    a.axhline(0,color=ink,lw=.8)
    a.bar(x-.16,[.3,-.05,.75],.32,color=blue,label="Unconstrained")
    a.bar(x+.16,[.275,0,.725],.32,color=green,label="Positive")
    a.set(xlabel="$E$",ylabel="Residue",xticks=x,ylim=(-.1,.85))
    a.legend(loc="upper left")
    t = np.linspace(.25,2.25,250)
    curve(b,t,t/(1+t*t),green,"Positive fit")
    b.errorbar(y,-im,yerr=sd,fmt="o",capsize=4,color=blue,label="Data")
    b.set(xlabel="$y$",ylabel=r"$-\mathrm{Im}\,G(iy)$")
    b.legend(loc="lower right")
    save(fig,"spectral-fit")


def batch():
    fig,(a,b) = panels("Dispersive part", "Absorptive part",height=3.1)
    x = np.linspace(-2,2,501)
    y = np.linspace(0,3.2,401)
    u = x+1j*y[:,None]
    # The limiting product (1-zeta^2) log(zeta +/- 1) vanishes at either edge.
    term = np.zeros_like(u)
    inside = (u!=1)&(u!=-1)
    v = u[inside]
    term[inside] = (1-v*v)*(np.log(v+1)-np.log(v-1))
    g = .75*(2*u+term)
    w,eta = inputs("batch")
    field(a,x,y,g.real,r"$\mathrm{Re}\,G$",signed,vmin=-2,vmax=2)
    field(b,x,y,-g.imag,r"$-\mathrm{Im}\,G$",vmin=0,vmax=2.4)
    for ax in (a,b):
        ax.set(xlabel=r"$\mathrm{Re}\,\zeta$",ylabel=r"$\mathrm{Im}\,\zeta$")
        ax.scatter(w,eta,color=orange,s=35,edgecolor="white",clip_on=False,zorder=4)
    save(fig,"batch")


def tail():
    fig,(a,b) = panels("Half the weight outside the window", "Dispersion at the matching point")
    x,y = inputs("spectral-tail")
    s = z.Spectrum(x,y)
    curve(a,x,y,green,"Measured",fill=True)
    r = np.linspace(1,4,501)
    for sign in (-1,1):
        curve(a,sign*r,.25/r**2,blue,"Tail" if sign>0 else None,fill=True)
    a.set(xlabel="$E$",ylabel="$A(E)$",ylim=(0,.35))
    a.legend(loc="upper center",ncol=2)
    for sign in (-1,1):
        u = 1+sign*np.geomspace(.0001,.65,401)
        curve(b,u,s(u).real,orange,"Cutoff" if sign==1 else None,"--")
    u = np.linspace(.35,1.65,501)
    full = [z.completed_transform(s,v,[0,0,.25]).value.real for v in u]
    curve(b,u,full,green,"Completed")
    points(b,1,reference("spectral-tail")[2,2])
    b.set(xlabel=r"$\omega$",ylabel=r"$\mathrm{Re}\,G^R(\omega)$")
    b.legend(loc="upper right")
    save(fig,"spectral-tail")


def weighted():
    fig,(a,b) = panels("Interpolation across three knots", "High-frequency coefficient")
    e,y = inputs("weighted-band")
    x = np.linspace(-1,1,501)
    w = np.geomspace(1.05,1e14,351)
    for mode,color,label,style in [(z.Interpolation.steffen,green,"Steffen","-"),
                                   (z.Interpolation.linear,blue,"Linear","--")]:
        s = z.Spectrum(e,y,interpolation=mode)
        curve(a,x,[s.continuum(v).real for v in x],color,label,style)
        values = [v*v*s.weighted(v,1).real for v in w]
        curve(b,w,values,color,style=style)
        points(b,w[-1],s.moment(2).real,color)
    points(a,e,y,ink)
    a.set(xlabel="$E$",ylabel="$A(E)$",ylim=(-.05,1.36))
    a.legend(loc="upper center",ncol=2)
    b.set(xscale="log",xlabel="$z$",ylabel="$z^2 H_1(z)$",xticks=10.**np.arange(0,15,3))
    b.text(1e7,.21,r"$1/5$",color=green)
    b.text(1e7,.175,r"$1/6$",color=blue)
    save(fig,"weighted-band")


def jackknife():
    fig,(a,b) = panels("Same means, different correlations", "Ratios after one deletion")
    g,f = inputs("jackknife")
    for col,color,label,style in [(f,green,"Paired","-"),(f[::-1],orange,"Reversed","--")]:
        curve(a,g,col,color,label,style)
        points(a,g,col,color)
        ratio = (col.sum()-col)/(g.sum()-g)
        points(b,np.arange(1,5),ratio,color)
    a.set(xlabel="$G$",ylabel="$F$",xticks=g,ylim=(1.5,10.5))
    a.legend(loc="upper center",ncol=2)
    b.axhline(f.mean()/g.mean(),color=grey,ls=":")
    b.set(xlabel="Omitted bin",ylabel=r"$\theta_{(-j)}$",xticks=[1,2,3,4],xlim=(.5,4.5))
    save(fig,"jackknife")


def fit_errors():
    fig,(a,b) = panels("Paired estimates of residue and damping", "Total quasiparticle half-width")
    w = np.arange(-3,4)/8
    amp = inputs("fit-errors")[:,None]
    bare = 1/(w+.25j)
    bins = 1/(w+.25j-amp*(-2*w-1j*(.01+w*w)))
    sigma = z.propagate_dyson(bare,z.jackknife_mean(bins),inverse=True)
    fit = z.propagate_low_energy(w,sigma,.375)
    np.testing.assert_allclose(np.r_[fit.value,fit.error,fit.covariance()[0,1]],reference("fit-errors"))
    width = z.propagate(lambda y:y[0]*(.25+y[1]),fit)
    xv = np.linspace(.285,.405,251)
    yv = np.linspace(.008,.020,201)
    levels = xv*(.25+yv[:,None])
    contours = a.contour(xv,yv,levels,levels=[.08,.09,.10],colors=grey,linewidths=.9)
    a.clabel(contours,fmt="%.2f",fontsize=9,manual=[(.30,.017),(.335,.017),(.38,.014)])
    points(a,*fit.replicas.T)
    points(a,*fit.value,orange,marker="D")
    a.set(xlabel="$Z$",ylabel="$c$")
    b.axhspan(width.value-width.error,width.value+width.error,color=orange,alpha=.16)
    b.axhline(width.value,color=orange,lw=2)
    points(b,range(1,5),width.replicas)
    b.set(xlabel="Omitted bin",ylabel=r"$Z(0.25+c)$",xticks=range(1,5),xlim=(.5,4.5),ylim=(.078,.105))
    save(fig,"fit-errors")


def resolution():
    fig,(a,b) = panels("Two broadened lines", "Shift from the reference",ratios=[1.15,1])
    poles = [z.Pole(*row) for row in inputs("resolution").T]
    x = np.arange(-6,7)/4
    for width,color,style in [(.5,green,"-"),(.65,blue,"--")]:
        y = z.broaden(poles,x,width).real
        curve(a,x,y,color,rf"$b={width}$",style)
        points(a,x,y,color)
    a.legend(loc="upper center",ncol=2)
    a.set(xlabel="$E$",ylabel="$A(E)$",ylim=(0,.78))
    shift = reference("resolution")[1:]
    b.barh(np.arange(4),1000*shift,.54,color=np.where(shift<0,orange,violet))
    b.axvline(0,color=ink,lw=1)
    b.set(xlabel=r"$10^3\,(Y-Y_{\rm ref})$",yticks=np.arange(4),
          yticklabels=["Binning","Interpolation","Broadening","Exterior"])
    b.invert_yaxis()
    save(fig,"resolution")


if __name__ == "__main__":
    reconstruction()
    spectral_fit()
    batch()
    tail()
    weighted()
    jackknife()
    fit_errors()
    resolution()
