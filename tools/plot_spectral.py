"""Independent limits for the inverse, bath, diagram and consistency examples."""
import numpy as np
from plot_common import blue, curve, green, grey, inputs, orange, panels, points, reference, save


def zeros():
    fig, (a,b) = panels("Weight at the pseudogap", "Marginal case, $r=1$")
    r, weight, _, apparent = reference("soft-zero")
    eta = inputs("soft-zero")[1,0]
    x = np.linspace(.35,2.1,350)
    curve(a,x,np.maximum(0,(x-1)/(x+1)),green,"Residue")
    points(a,r,weight)
    points(a,r,apparent,orange,rf"$\eta={eta:g}$",marker="D")
    a.set(xlabel=r"Exponent $r$", ylabel="Weight", ylim=(-.025,.4))
    a.legend(loc="upper left")
    h = np.geomspace(1e-12,.1,300)
    curve(b,h,1/np.log1p(h**-2)-h**2,orange)
    points(b,[eta],apparent[r == 1],orange,marker="D")
    b.axhline(0,color=green,lw=2)
    b.set(xscale="log",xlabel=r"Resolution $\eta$",ylabel=r"$-\eta\,\mathrm{Im}\,\Delta(i\eta)$",
          ylim=(-.008,.22))
    save(fig,"soft-zero")


def bath():
    fig, (a,b) = panels("Two noncommuting channels", "Bath seen by orbital 0")
    e = np.linspace(-1,1,100)
    curve(a,e,(1-e)/2,green,"Channel A",fill=True)
    curve(a,e,(1+e)/2,blue,"Channel B")
    for x,c in [(-1/3,green),(1/3,blue)]:
        a.axvline(x,ymax=.73,color=c,ls="--")
    a.set(xlabel=r"Energy $E$",ylabel="Continuum coefficient",ylim=(0,1.42))
    a.legend(loc="upper center",ncol=2)
    w, _, full, short = reference("matrix-block-chain")
    x = np.geomspace(.04,6,300)
    term = lambda e: x/(x*x+e*e)
    curve(b,x,2*term(1/3)+term(2),green,"Full")
    curve(b,x,2*term(5/6)+term(1/3),orange,"One block")
    points(b,w,-full)
    points(b,w,-short,orange)
    b.set(xscale="log",xlabel=r"$\omega$",ylabel=r"$-\mathrm{Im}\,\Delta_{00}(i\omega)$")
    b.legend(loc="upper right")
    save(fig,"matrix-block-chain")


def diagrams():
    fig, (a,b) = panels("Static variance and pair residue", "Oscillator sidebands")
    e, _, w, _ = inputs("local-diagrams")[:,0]
    temp, stat, pp, _, low, high = reference("local-diagrams")
    x = np.linspace(.04,1.1,300)
    p, n = 1/(1+np.exp(e/x)), 1/np.expm1(w/x)
    for ax,y,data,c,label in [(a,p*(1-p),stat,green,"Static"),(a,1-2*p,pp,blue,"Pair"),
                              (b,n+p,low,orange,r"$E-\Omega$"),(b,n+1-p,high,green,r"$E+\Omega$")]:
        curve(ax,x,y,c,label)
        points(ax,temp,data,c)
        ax.set(xlabel=r"Temperature $T$",ylabel="Weight")
    a.legend(loc="upper right")
    b.legend(loc="lower right")
    save(fig,"local-diagrams")
    fig, (a,b) = panels("Particle–hole and second order", "Pair and mixed channels")
    q, ph, pp, _, _ = reference("matrix-vertex")
    x = np.linspace(-1,1,200)
    curve(a,x,(1+x)**2,green,"Hole conjugated")
    curve(a,x,(1-x)**2,grey,"Wrong index order","--")
    points(a,q,ph)
    a.legend(loc="upper center")
    curve(b,x,1+x*x,blue)
    points(b,q,pp,blue)
    for ax in (a,b):
        ax.set(xlabel=r"Relative amplitude $q$",ylabel="Integrated weight",ylim=(-.15,4.2))
    save(fig,"matrix-vertex")


def consistency():
    fig, (a,b) = panels("Global causality", "Two-line reference")
    y, eig, residual, _, _, _ = reference("causal-samples")
    x = np.linspace(-.52,0,350)
    v = (.5-x/3-np.hypot(.5+x/3,(.5-x)/2))/2
    a.axhline(0,color=grey,lw=1)
    a.fill_between(x,v,0,where=v < 0,color=orange,alpha=.25)
    curve(a,x,v)
    points(a,y,eig)
    curve(b,x,abs(x+.3),blue)
    points(b,y,residual,blue)
    a.set(ylabel=r"$\lambda_{\min}(P)$")
    b.set(ylabel=r"$|G(3i)-G_{\rm ref}(3i)|$")
    for ax in (a,b):
        ax.set(xlabel=r"$y=\mathrm{Im}\,G(3i)$")
    save(fig,"causal-samples")
    fig, (a,b) = panels("Projected Green’s function", "Frequency derivative")
    w, g, dg, _ = reference("matrix-downfold")
    x = np.linspace(0,3,300)
    curve(a,x,x/(1+x*x))
    points(a,w,-g)
    b.axhline(0,color=grey,lw=1)
    curve(b,x,(x*x-1)/(1+x*x)**2,blue)
    points(b,w,dg,blue)
    a.set(xlabel=r"$\omega$",ylabel=r"$-\mathrm{Im}\,g(i\omega)$")
    b.set(xlabel=r"$\omega$",ylabel=r"$\mathrm{Re}\,g'(i\omega)$")
    save(fig,"matrix-downfold")


def compression():
    fig, (a,b) = panels("Resolvent at $i$", "Occupation at $T=1/2$")
    _, lines, resolvent, occupation, measured = reference("controlled-bath")
    n = np.arange(1,33)
    e = [(2*np.arange(k)+1)/k-1 for k in n]
    v = 1/(3*n*n)
    bound = v*np.array([np.mean(1/(1+x*x)/np.hypot(1,np.maximum(0,abs(x)-1/k)))
                        for k,x in zip(n,e)])
    err = [np.mean(1/(1+x*x))-np.pi/4 for x in e]
    curve(a,n,bound,green,"Bound")
    points(a,lines,resolvent)
    curve(a,n,err,orange,"Actual error")
    points(a,lines,measured,orange)
    a.legend(loc="upper right")
    curve(b,n,v/(3*np.sqrt(3)),blue,"Bound")
    points(b,lines,occupation,blue)
    b.text(.95,.83,"Actual error = 0",ha="right",transform=b.transAxes)
    for ax in (a,b):
        ax.set(xscale="log",yscale="log",xlabel=r"Equal bins $N$",ylabel="Absolute error")
        ax.set_xticks([1,2,4,8,16,32],["1","2","4","8","16","32"])
    save(fig,"controlled-bath")


zeros()
bath()
diagrams()
consistency()
compression()
