"""NRG line shapes, self-energies and impurity baths in the worked examples."""
import numpy as np
import zeleno as z
from plot_common import (blue, curve, green, grey, ink, inputs, orange, panels,
                         points, pole, reference, save, sites, violet)


def nrg_files():
    fig,(a,b) = panels("Weights in the histogram", "Peak-based broadening")
    e,w,_ = inputs("nrg-files")
    x = np.linspace(-2,2,1601)
    for energy,weight in zip(e,w):
        color = orange if energy == 0 else green
        a.vlines(energy,0,weight,color=color,lw=3)
        points(a,energy,weight,color)
        y = z.nrg_broaden([z.Pole(energy,weight)],x,.4,.1,z.Crossover.peak).real
        curve(b,x,y,color,fill=True)
    a.text(0,.31,"Elastic",color=orange,ha="center")
    a.set(xlim=(-1.5,1.5),ylim=(0,.56),xlabel="$E$",ylabel="Line weight",xticks=e)
    b.set(xlabel=r"$\omega$",ylabel=r"$A(\omega)$",ylim=(0,1.65))
    np.testing.assert_allclose(reference("nrg-files")[-1],w[e==0]/(.1*np.sqrt(np.pi)))
    save(fig,"nrg-files")


def crossover():
    fig,(a,b) = panels("Twist-averaged spectrum", "Contribution of the elastic line")
    rows = inputs("nrg-crossover").T
    poles = z.z_average([[z.Pole(e,w) for j,e,w in rows if j==i] for i in (1,2)])
    zero = [p for p in poles if p.energy==0]
    x = np.linspace(-.4,.4,1601)
    w,peak,out = reference("nrg-crossover")
    for mode,color,style,label,data in [(z.Crossover.peak,green,"-","Peak",peak),
                                        (z.Crossover.output,orange,"--","Output",out)]:
        def broaden(lines,freq):
            return z.nrg_broaden(lines,freq,.4,.1,mode).real
        np.testing.assert_allclose(broaden(poles,w),data,atol=1e-13)
        curve(a,x,broaden(poles,x),color,label,style)
        points(a,w,data,color)
        curve(b,x,broaden(zero,x),color,style=style,fill=True)
    a.set(xlabel=r"$\omega$",ylabel=r"$A(\omega)$",ylim=(0,3.2))
    a.legend(loc="upper right",ncol=2)
    b.set(xlim=(-.2,.2),xticks=[-.2,-.1,0,.1,.2],xlabel=r"$\omega$",ylabel=r"$A_0(\omega)$",ylim=(0,1.56))
    for t in (-.1,.1):
        b.axvline(t,ls=":",color=grey,lw=1)
    save(fig,"nrg-crossover")


def thermal_mesh():
    fig,(a,b) = panels("Sampling the thermal kernel", "Thermally averaged DOS")
    e,y = inputs("thermal-mesh")
    w,coarse,exact = reference("thermal-mesh")
    x = np.linspace(-1.5,1.5,601)
    kernel = 1/(.8*np.cosh(x/.4)**2)
    curve(a,x,np.interp(x,e,y),grey,"DOS","--")
    curve(a,x,kernel,blue,r"$-f'$",fill=True)
    points(a,e,np.interp(e,x,kernel),blue)
    a.set(xlabel="$E$",ylabel="Inverse energy",ylim=(0,1.38))
    a.legend()
    def tail(x):
        return .2*np.log1p(np.exp(-np.abs(x)/.2))
    smooth = np.interp(x,e,y)+tail(x+1)-2*tail(x)+tail(x-1)
    np.testing.assert_allclose(np.interp(w,x,smooth),exact)
    curve(b,x,smooth,green,"Integral",fill=True)
    points(b,w,coarse,orange,"Cell sum","D")
    b.set(xlabel=r"$\omega$",ylabel=r"$\bar A(\omega)$",ylim=(-.045,.93))
    b.legend(loc="upper right")
    save(fig,"thermal-mesh")


def adaptive():
    fig,(a,b) = panels("Logarithmic broadening", "After thermal convolution")
    runs = [z.AdaptiveRun(t,2.,.1,1.,"spectrum",False,[z.AdaptivePole(e,s,w)],elastic)
            for t,e,s,w,elastic in inputs("nrg-adaptive").T]
    x = np.linspace(-.21,.21,2101)
    first = z.adaptive_broaden(runs,x,alpha=1.)
    curve(a,x,first.density.real,green,fill=True)
    pole(a,0,67,rf"$W_0={first.elastic.real:g}$")
    a.set(xlabel=r"$\omega$",ylabel=r"$A_c(\omega)$",ylim=(0,123))
    x = np.linspace(-.25,.25,501)
    y = z.adaptive_convolve(runs,x,1.,.03,z.Convolution.fermi_derivative).real
    w,_,data = reference("nrg-adaptive")
    np.testing.assert_allclose(np.interp(w,x,y),data,rtol=1e-9)
    curve(b,x,y,green,"Total",fill=True)
    curve(b,x,first.elastic.real/(.12*np.cosh(x/.06)**2),orange,"Elastic","--")
    points(b,w,data)
    b.set(xlabel=r"$\omega$",ylabel=r"$A(\omega)$",ylim=(0,4.55))
    b.legend(loc="upper center",ncol=2)
    save(fig,"nrg-adaptive")


def low_energy():
    fig,(a,b) = panels("Quasiparticle residue", "Zero-frequency damping")
    w,re,im = inputs("low-energy")
    residue,c = reference("low-energy")
    curve(a,w,re,blue)
    points(a,w,re,blue)
    a.axvspan(-.1,.1,color=blue,alpha=.09)
    a.text(-.18,-.16,rf"$Z={residue}$",color=blue,fontsize=12)
    a.set(xlabel=r"$\omega$",ylabel=r"$\mathrm{Re}\,\Sigma^R$")
    x = np.linspace(-.06,.06,1201)
    b.axhspan(1e-7,1e-4,color=grey,alpha=.15)
    b.text(-.057,4e-7,"Below resolution",color=grey)
    curve(b,x,c+x*x,green)
    curve(b,w[2:5:2],-im[2:5:2],orange,"Secant","--")
    points(b,w[2:5],-im[2:5])
    b.set(yscale="log",ylim=(2e-7,.03),xlabel=r"$\omega$",ylabel=r"$-\mathrm{Im}\,\Sigma^R$")
    b.legend(loc="upper center")
    save(fig,"low-energy")


def estimators():
    fig,(a,b) = panels("Broadened Hubbard transitions", "Sign of the damping")
    w = np.linspace(-3,3,601)
    for center,width,color in [(-1,.3,blue),(1,.1,violet)]:
        curve(a,w,.5*width/(np.pi*((w-center)**2+width**2)),color,
              rf"$\eta={width}$",fill=True)
    a.legend(loc="upper left")
    a.set(xlabel=r"$\omega$",ylabel=r"$A_\eta(\omega)$",ylim=(0,1.74))
    w = np.linspace(1.34,4,401)
    b.axhline(0,color=ink,lw=1)
    curve(b,w,.2/(w*w+.04),green,"Symmetric")
    ratio = (.2-.1*w)/(w*w+.04)
    curve(b,w,ratio,orange,"Ratio","--")
    b.fill_between(w,ratio,0,where=ratio<0,color=orange,alpha=.28)
    points(b,3,reference("estimator-comparison")[2,0],orange)
    b.set(xlabel=r"$\omega$",ylabel=r"$-\mathrm{Im}\,\Sigma^R$",ylim=(-.023,.12))
    b.legend(loc="upper right")
    save(fig,"estimator-comparison")


def hybridization():
    fig,(a,b) = panels("The asymmetric dimer", "Extracting the bath tail", ratios=[.8,1.4])
    sites(a,[(.18,.54),(.82,.54)],[(r"$-\frac{1}{2}$",green),(r"$+\frac{1}{2}$",blue)],
          [(0,1,r"$\sqrt{3}/2$")])
    for x,label in [(.18,"Local"),(.82,"Bath")]:
        a.text(x,.3,label,ha="center")
    dos = z.Spectrum(poles=[z.Pole(e,w) for e,w in inputs("hybridization").T])
    w = 10.**np.arange(0,13)
    stable = np.array([z.lattice_hybridization(dos,1j*u).value for u in w])
    direct = np.array([z.hybridization(1j*u+.5,dos(1j*u)).value for u in w])
    curve(b,w,-w*stable.imag,green,"Weighted integral")
    points(b,w,-w*direct.imag,orange,"Sampled Dyson equation")
    b.set_yscale("symlog",linthresh=1,linscale=2)
    b.set_yticks([-1e3,-1,0,.75,1e3,1e6],
                 [r"$-10^3$","-1","0","0.75",r"$10^3$",r"$10^6$"])
    b.set(xscale="log",xlabel=r"$\omega$",ylabel=r"$-\omega\,\mathrm{Im}\,\Delta(i\omega)$",
          xticks=w[::3])
    b.legend(loc="upper left")
    save(fig,"hybridization")


def gapped_bands():
    fig,(a,b,c) = panels("Local DOS", "Zero in the gap", "Bath spectrum")
    x,y = inputs("gapped-bands")
    s = z.Spectrum(x,y)
    curve(a,x,y,green,fill=True)
    a.set(xlabel="$E$",ylabel="$A(E)$",ylim=(0,1.1))
    w = np.linspace(-.999,.999,601)
    curve(b,w,s(w).real,blue)
    b.axhline(0,color=ink,lw=1)
    e,r,_ = reference("gapped-bands")
    points(b,e,0,orange)
    b.set(xlabel="$E$",ylabel=r"$\mathrm{Re}\,G(E)$")
    w = 1+np.sin(np.linspace(.0001,np.pi/2-.0001,601))**2
    for sign in (-1,1):
        curve(c,sign*w,(1/s(sign*w)).imag/np.pi,green,fill=True)
    pole(c,0,.205,rf"$R={r:.3f}$")
    c.set(xlim=(-2.2,2.2),ylim=(0,.26),xlabel="$E$",ylabel=r"$A_{\Delta,c}(E)$")
    save(fig,"gapped-bands")


def separation():
    fig,(a,b) = panels("Two auxiliary levels", "Residue of the inverse propagator")
    sites(a,[(.2,.75),(.72,.5),(.2,.25)],[(r"$\Sigma$",violet),("$d$",ink),("Bath",green)],
          [(1,0,"$s$"),(1,2,"$V$")])
    s,v = inputs("pole-separation")
    _,total,sigma,bath = reference("pole-separation")
    np.testing.assert_allclose(total,s*s+v*v)
    b.barh([1,0],sigma,.42,color=violet,label=r"$s^2$")
    b.barh([1,0],bath,.42,left=sigma,color=green,label=r"$V^2$")
    b.set(yticks=[1,0],yticklabels=[f"$V={u:g}$" for u in v],ylim=(-.5,1.6),
          xlabel=r"Residue of $-G^{-1}$")
    b.legend(ncol=2,loc="upper right")
    save(fig,"pole-separation")


def bath_pole():
    fig,(a,b) = panels("Tracking the zero of $G$", "Pole position and residue")
    samples = inputs("bath-pole").T
    x,r,sx,sr,cov = reference("bath-pole")
    e = np.linspace(.1,.42,401)
    a.axhline(0,color=ink,lw=1)
    for j in range(len(samples)+1):
        full = j==len(samples)
        p,m = (samples if full else np.delete(samples,j,axis=0)).mean(axis=0)
        y = p/(e-m+1)+(1-p)/(e-m-1)
        a.plot(e,y,color=ink if full else green,lw=2.3 if full else 1,alpha=1 if full else .65)
        if not full:
            points(b,m+2*p-1,4*p*(1-p))
    points(a,x,0,orange)
    a.set(xlabel="$E$",ylabel="$G(E)$")
    b.errorbar(x,r,xerr=sx,yerr=sr,fmt="o",color=orange,capsize=4,zorder=5)
    b.set(xlabel="$x$",ylabel="$R$",xlim=(.17,.35),ylim=(.889,.982))
    b.text(.34,.97,rf"$\rho={cov/(sx*sr):.3f}$",color=grey,ha="right")
    save(fig,"bath-pole")


if __name__ == "__main__":
    nrg_files()
    crossover()
    thermal_mesh()
    adaptive()
    low_energy()
    estimators()
    hybridization()
    gapped_bands()
    separation()
    bath_pole()
