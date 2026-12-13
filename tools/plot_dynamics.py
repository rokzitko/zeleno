"""Time contours, thermal distributions and nonequilibrium spectral functions."""
import numpy as np
import zeleno as z
from plot_common import (blue, curve, field, green, grey, ink, inputs, orange,
                         panels, points, reference, save, signed, violet)
from matplotlib.colors import SymLogNorm
from matplotlib.patheffects import withStroke


def convergence(ax,n,first,second,labels):
    for data,color,label in zip([first,second],[green,orange],labels):
        curve(ax,n,data,color,label)
        points(ax,n,data,color)
    ax.set(xscale="log",yscale="log",xlabel="Intervals per branch",ylabel="Absolute error")
    ax.set_xticks(n,[str(int(u)) for u in n])
    ax.minorticks_off()
    ax.set_yticks([1,1e-2,1e-4])
    ax.legend(loc="center")


def contour():
    fig,(a,b,c) = panels("Time contour", "Initial correlations", "Error at the final time", ratios=[.9,1,1.15])
    ui,uf,beta,end,_ = inputs("contour")[:,0]
    a.axis("off")
    a.set(xlim=(-.2,1.16),ylim=(-.23,1.18))
    for start,stop,color in [((0,1),(1,1),green),((1,.81),(0,.81),blue),((0,.81),(0,0),violet)]:
        a.annotate("",stop,start,arrowprops=dict(arrowstyle="-|>",lw=2.4,color=color,
                   shrinkA=0,shrinkB=0,mutation_scale=15))
    a.plot([1,1],[.81,1],color=grey,ls=":")
    a.text(-.1,1,"0",ha="right",va="center")
    a.text(1.05,.86,"$t_f$")
    a.text(.5,1.05,"$U_f$",ha="center",va="bottom")
    a.text(.09,.37,"$U_i$",color=violet)
    a.text(0,-.15,r"$-i\beta$",ha="center")
    t = np.linspace(0,end,301)
    for initial,color in [(ui,green),(0,grey),(-ui,orange)]:
        f = 1/(1+np.exp(beta*initial/2))
        y = (f-.5)*np.sin(uf*t/2)
        curve(b,t,y,color)
        b.text(1.06,1.21*y[-1]+.018,rf"$U_i={initial:g}$",ha="center",color=color)
    b.set(xlabel="$t$",ylabel=r"$\mathrm{Re}\,G^<(t,0)$",ylim=(-.41,.43))
    convergence(c,*reference("contour"),["Full contour","Real branches only"])
    save(fig,"contour")


def fluctuation():
    fig,(a,b) = panels("Keldysh component", "Thermal mismatch at fixed reference")
    x = np.linspace(-1.3,1.3,521)
    w = inputs("fluctuation")
    shift,_,_,errors = reference("fluctuation")
    for delta,color,style,err in zip(shift,[ink,green,orange],["-","--","-."],errors):
        y = -2*np.tanh(2*(x-delta))/(1+x*x)
        curve(a,x,y,color,rf"$\delta={delta:g}$",style)
        diff = abs(y+2*np.tanh(2*x)/(1+x*x))
        data = np.interp(w,x,diff)
        np.testing.assert_allclose(data.max(),err,atol=1e-14)
        curve(b,x,diff,color,style=style)
        points(b,w,data,color)
    a.set(xlabel=r"$\omega$",ylabel=r"$\mathrm{Im}\,G^K$",ylim=(-1.5,2.38))
    a.legend(loc="upper center",ncol=3)
    b.set(xlabel=r"$\omega$",ylabel=r"$|G^K_\delta-G^K_0|$",ylim=(-.09,1.85))
    save(fig,"fluctuation")


def memory():
    fig,(a,b) = panels("Retarded propagator", "Memory cutoff versus time step")
    end,cut,_ = inputs("memory")[:,0]
    lag = np.linspace(0,end,501)
    x = np.cos(lag)
    s = np.maximum(0,lag-cut)
    short = x+s*np.sin(s)/2
    curve(a,lag,x,green,"Full")
    curve(a,lag,short,orange,"Truncated","--")
    a.fill_between(lag,x,short,color=orange,alpha=.19)
    a.axvline(cut,color=grey,ls=":")
    a.set(xlabel="Lag $s$",ylabel=r"$-\mathrm{Im}\,G^R(s)$")
    a.legend(loc="lower left")
    n,err,drift,_ = reference("memory")
    convergence(b,n,err,drift,["Full at final time","Maximum drift"])
    b.set_ylabel("Absolute change")
    save(fig,"memory")


def quench():
    fig,(a,b) = panels("Transient spectral density", "Between the poles",height=3.12)
    q = z.Quench([z.Transition(*row) for row in inputs("quench").T])
    t = np.linspace(0,np.pi,401)
    w = np.linspace(-2,6,801)
    y = np.array([-q.at(u)(w+.1j).imag/np.pi for u in t])
    field(a,w,t/np.pi,y,r"$A_\eta$",signed,norm=SymLogNorm(.02,vmin=-2,vmax=2))
    a.set(xlabel=r"$\omega$",ylabel=r"Earlier time $t/\pi$")
    x = np.array([-q.at(u)(0).imag/np.pi for u in t])
    curve(b,t/np.pi,x,blue,r"$\eta=0$")
    b.fill_between(t/np.pi,x,0,where=x<0,color=orange,alpha=.26)
    curve(b,t/np.pi,y[:,w==0].ravel(),grey,r"$\eta=0.1$","--")
    points(b,.25,reference("quench")[1],orange)
    b.set(xlabel=r"Earlier time $t/\pi$",ylabel=r"$A(0,t)$",ylim=(-.21,.32))
    b.legend(loc="upper left",ncol=2)
    save(fig,"quench")


def wigner():
    fig,(a,b) = panels("Two-time propagator", "Finite observation interval",height=3.12)
    u,center,omega,cut,n = inputs("wigner")[:,-1]
    t = np.linspace(0,2*center,int(n)+1)
    x,y = t[:,None],t[None,:]
    lesser = 1j*np.cos(x)*np.cos(y)
    greater = -1j*np.exp(-1j*u*(x-y))*np.sin(x)*np.sin(y)
    retarded = np.where(x>=y,greater-lesser,0)
    field(a,t,t,-retarded.imag,r"$-\mathrm{Im}\,G^R$",signed,vmin=-1,vmax=1)
    a.set(aspect="equal",xlabel="$t_2$",ylabel="$t_1$")
    a.plot(t,t,":",color="white",lw=1)
    a.annotate("",(0,t[-1]),(center,center),
               arrowprops=dict(color="white",arrowstyle="-|>",lw=1.7,mutation_scale=14,
                               path_effects=[withStroke(linewidth=3,foreground=ink)]))
    points(a,center-cut/2,center+cut/2,orange)
    trace = z.Keldysh(t,lesser,greater).wigner_trace(z.Component.retarded,center)
    short = trace.truncated(cut)
    w = np.linspace(-6,10,501)
    for series,color,style,name in [(trace,green,"-","1.5"),(short,orange,"--","1")]:
        values = np.array([series.transform(f) for f in w])
        curve(b,w,-values.imag,color,"$L="+name+"$",style)
        points(b,omega,-series.transform(omega).imag,color)
    b.set(xlabel=r"$\omega$",ylabel=r"$-\mathrm{Im}\,G_L^R(T,\omega)$",ylim=(-.16,.83))
    b.legend(ncol=2,loc="upper center")
    np.testing.assert_allclose(abs(trace.transform(omega)-short.transform(omega)),reference("wigner")[-1,-1])
    save(fig,"wigner")


if __name__ == "__main__":
    contour()
    fluctuation()
    memory()
    quench()
    wigner()
