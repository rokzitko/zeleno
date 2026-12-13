"""Equilibrium spectra, singularities and thermal observables in the worked examples."""
import numpy as np
import zeleno as z
from plot_common import (blue, curve, field, green, grey, ink, inputs, orange,
                         panels, points, pole, reference, save, violet)
from matplotlib.colors import LogNorm


def hard_gap():
    fig, (a,b,c) = panels("Host DOS", "In-gap solution", "Impurity spectrum",
                         ratios=[1,1.15,1.3])
    bands = inputs("hard-gap").T
    host = z.Spectrum.from_bands([z.Band([l,r],[h,h]) for l,r,h in bands])
    for l,r,h in bands:
        curve(a, [l,l,r,r], [0,h,h,0], fill=True)
        x = l+(r-l)*np.sin(np.linspace(.0001,np.pi/2-.0001,601))**2
        curve(c, x, -(1/(x-host(x))).imag/np.pi, fill=True)
    a.set(xlim=(-2.3,2.3), ylim=(0,.63), xlabel="Energy (eV)", ylabel=r"$\rho$ (eV$^{-1}$)")
    a.text(0,.26,"gap",ha="center",color=grey)
    x = np.linspace(-.97,.97,401)
    curve(b, x, x, blue, r"$E$")
    curve(b, x, host(x).real, green, r"$\Delta(E)$")
    b.text(.48,.82,r"$E$",color=blue)
    b.text(.16,-.86,r"$\Delta(E)$",color=green)
    points(b, 0, 0, orange)
    b.set(xlabel="Energy (eV)", ylabel="eV", xlim=(-1,1), ylim=(-1.5,1.5))
    middle, = z.bound_states(0,host,-1,1)
    outer, = z.bound_states(0,host,2,4)
    np.testing.assert_allclose(middle.weight, reference("hard-gap")[-1])
    pole(c, 0, .28, "2/3")
    for sign in (-1,1):
        pole(c, sign*outer.energy, .21, f"{outer.weight.real:.3f}")
    c.set(xlim=(-2.7,2.7), ylim=(0,.36), xlabel="Energy (eV)", ylabel=r"$A_c$ (eV$^{-1}$)")
    save(fig, "hard-gap")


def bound_level():
    fig, (a,b) = panels("Poles outside the band", "Partition of unit weight", height=3.05)
    w = np.linspace(-1.65,1.65,641)
    g = np.linspace(.05,3,601)
    u = w[:,None]+.0125j
    density = -(1/(u-g*(u-np.sqrt(u-1)*np.sqrt(u+1)))).imag/np.pi
    field(a, g, w, density, r"$A_\eta$", norm=LogNorm(.001,12))
    a.set(xlabel=r"$g=2V^2/D^2$", ylabel=r"$\omega/D$")
    a.axvline(1,ls=":",color="white",lw=1)
    x,zp,cont = reference("bound-level")[[0,2,3]]
    g = np.linspace(.05,3,591)
    weight = np.ones_like(g)
    weight[g>1] = 1/(2*g[g>1]-1)
    b.fill_between(g, 0, weight, color=green, alpha=.87)
    b.fill_between(g, weight, 1, color=orange, alpha=.87)
    b.axvline(1,color=ink,lw=1,ls=":")
    b.text(.87,.33,"Continuum",ha="center",color="white",weight="bold")
    b.text(2.16,.71,"Two poles",ha="center",color="white",weight="bold")
    points(b,x,cont,ink)
    np.testing.assert_allclose(cont+2*zp, 1)
    b.set(xlabel=r"$g$", ylabel="Integrated weight", xlim=(.05,3), ylim=(0,1))
    save(fig, "bound-level")


def shiba():
    fig, (a,b) = panels("Spin-up local DOS", "Spin-resolved bound states", height=3.05)
    alpha = np.linspace(0,2.3,521)
    w = np.linspace(-1.5,1.5,721)
    u = w[:,None]+.0125j
    gp, gm = [-(u+s)/np.sqrt(1-u*u) for s in (1,-1)]
    rho = -(.5*(gp/(1+alpha*gp)+gm/(1+alpha*gm))).imag/np.pi
    field(a,alpha,w,rho,r"$A_{\uparrow,\eta}$",norm=LogNorm(.001,24))
    a.set(xlabel=r"Exchange $\alpha$", ylabel=r"$\omega/\Delta$")
    x,e,weight = reference("shiba")[:3]
    for sign,color,label in [(1,green,r"$\uparrow$"),(-1,orange,r"$\downarrow$")]:
        line = sign*(1-alpha**2)/(1+alpha**2)
        curve(b,alpha,line,color)
        b.scatter(x,sign*e,s=260*weight,c=color,edgecolor="white",zorder=3)
        b.text(.2,sign*.59,label,fontsize=17,color=color,va="center")
        b.axhspan(sign,1.3*sign,color=grey,alpha=.16)
    b.axvline(1,color=grey,lw=1,ls=":")
    b.set(xlim=(0,2.3),ylim=(-1.3,1.3),xlabel=r"Exchange $\alpha$",ylabel=r"$E_b/\Delta$")
    save(fig, "shiba")


def ionic_chain():
    fig,(a,b) = panels("Sublattice DOS   ·   $m=0.75$", "Charge transfer")
    x,_,occ = reference("ionic-chain")[:3]
    m = x[1]
    e = np.linspace(m+1e-5,np.hypot(m,1)-1e-5,1201)
    for sign,color,label in [(1,green,"A"),(-1,violet,"B")]:
        for side in (-1,1):
            y = (e+side*sign*m)/(np.pi*np.sqrt((e**2-m**2)*(1+m**2-e**2)))
            curve(a,side*e,y,color,label if side>0 else None,fill=True)
    a.set(xlabel=r"$E$",ylabel=r"$A_i(E)$",xlim=(-1.4,1.4),ylim=(0,3.8))
    a.legend(loc="upper center",ncol=2)
    a.text(0,1.15,r"$2m$",ha="center",color=grey)
    a.annotate("",(.75,.95),(-.75,.95),arrowprops=dict(arrowstyle="<->",color=grey))
    m = np.linspace(0,1.6,401)
    k = (np.arange(2048)+.5)*np.pi/4096
    n = .5*(1-(m[:,None]/np.hypot(m[:,None],np.cos(k))).mean(axis=1))
    np.testing.assert_allclose(np.interp(x,m,n),occ,atol=5e-6)
    for y,vals,color,label in [(n,occ,green,"A"),(1-n,1-occ,violet,"B")]:
        curve(b,m,y,color)
        points(b,x,vals,color)
        b.text(1.38,.2 if label=="A" else .8,label,color=color,weight="bold")
    b.set(xlabel=r"Staggering $m$",ylabel=r"$n_i$ per spin",ylim=(0,1))
    save(fig,"ionic-chain")


def bcc_peak():
    fig,(a,b,c) = panels(r"bcc   ·   $k_z=0$", "Mean DOS", "Integrated weight",
                         height=2.9,ratios=[1,1.1,1.1])
    k = np.linspace(-2,2,401)
    q = np.cos(np.pi*k/2)
    field(a,k,k,-q[:,None]*q[None,:],r"$E/D$",cmap="coolwarm",vmin=-1,vmax=1)
    for t in [-1,1]:
        a.axhline(t,color=ink,lw=1.1)
        a.axvline(t,color=ink,lw=1.1)
    a.set(aspect="equal",xticks=[-2,0,2],yticks=[-2,0,2],xlabel=r"$k_x/\pi$",ylabel=r"$k_y/\pi$")
    h = np.geomspace(1e-2,1e-6,201)
    l = np.log(8/h)
    w = 4*h/np.pi**3*(l*l+2*l+2-np.pi**2/4)
    x,_,total,mean = reference("bcc-peak")
    for ax,y,data,color,label in [(b,w/(2*h),mean,green,r"$W/(2h)$"),(c,w,total,orange,r"$W$")]:
        curve(ax,1/h,y,color)
        points(ax,1/x,data,color)
        ax.set(xscale="log",xticks=[1e2,1e4,1e6],xlabel=r"$D/h$",ylabel=label)
    c.set_yscale("log")
    save(fig,"bcc-peak")


def sampled():
    fig,(a,b) = panels(r"Dyson splitting   ·   $\eta=0.125$", "Imaginary-frequency axis")
    w,_,im = inputs("sampled")
    density = reference("sampled")[1]
    curve(a,w,-im/np.pi,grey,"Bare","--")
    curve(a,w,density,green,"Dressed",fill=True)
    a.set(xlabel=r"$\omega$",ylabel=r"$A_\eta(\omega)$",ylim=(0,2.8))
    a.legend()
    u = np.linspace(.28,4,401)
    wn = z.matsubara_grid(5,8).imag
    for e2,color,style in [(0,grey,"--"),(.25,green,"-")]:
        curve(b,u,u/(u*u+e2),color,style=style)
        points(b,wn,wn/(wn*wn+e2),color)
    b.set(xlabel=r"$\omega_n$",ylabel=r"$-\mathrm{Im}\,G(i\omega_n)$",ylim=(0,3.7))
    save(fig,"sampled")


def mixed_spectrum():
    fig,(a,b) = panels("Poles and continuum", "Cumulative spectral weight")
    x,y = inputs("mixed-spectrum")
    curve(a,x,y,green,fill=True)
    pole(a,-3,.18,"0.20")
    pole(a,3,.27,"0.30")
    a.set(xlim=(-3.75,3.75),ylim=(0,.35),xlabel=r"$E$",ylabel=r"$A_c(E)$")
    e = np.r_[-3.75,-3,np.linspace(-3,3,601),3,3.75]
    p = np.clip(e,-2,2)
    integral = .25+p/4-p*np.abs(p)/16
    curve(b,e,integral,green,"Continuum","--")
    total = integral.copy()
    total[2:] += .2
    total[-2:] += .3
    curve(b,e,total,ink,"Full")
    n = reference("mixed-spectrum")[2]
    b.plot([-3.75,0,0],[n,n,0],":",color=orange)
    points(b,0,n,orange)
    b.text(-.18,n+.04,rf"$n={n}$",color=orange,ha="right")
    b.set(xlim=(-3.75,3.75),ylim=(0,1.08),xlabel=r"$E$",ylabel=r"$\int_{-\infty}^E dA$")
    b.legend(loc="upper left")
    save(fig,"mixed-spectrum")


def band_shapes():
    fig,(a,b) = panels("Three normalized bands", "Imaginary-axis propagator")
    e = np.linspace(-.9999,.9999,1601)
    u = np.geomspace(.04,6,301)
    w,*values = reference("band-shapes")
    for density,y,color,style,label,data in [
            (2*np.sqrt(1-e*e)/np.pi,2/(np.hypot(1,u)+u),green,"-","Semicircle",values[0]),
            (1/(np.pi*np.sqrt(1-e*e)),1/np.hypot(1,u),orange,"--","Chain",values[1]),
            (.5+0*e,np.arctan(1/u),blue,"-.","Box",values[2])]:
        curve(a,e,density,color,label,style)
        curve(b,u,y,color,style=style)
        points(b,w,data,color)
    a.set(xlim=(-1,1),xticks=[-1,-.5,0,.5,1],ylim=(0,1.55),xlabel=r"$E/D$",ylabel=r"$D\rho(E)$")
    a.legend(loc="upper center",ncol=2)
    b.set(xscale="log",ylim=(0,2.05),xlabel=r"$\omega/D$",ylabel=r"$-D\,\mathrm{Im}\,G(i\omega)$")
    save(fig,"band-shapes")


def gap_test():
    fig,(a,b) = panels("Spectral thresholds", "Extrapolation to zero threshold")
    x,hard,soft = inputs("gap-test")
    c,l,r,u,v = reference("gap-test")
    for y,color,style,label,width in [(hard,green,"-","Hard gap",r-l),(soft,orange,"--","Pseudogap",v-u)]:
        curve(a,x,y,color,label,style)
        curve(b,c,width,color,style=style)
        points(b,c,width,color)
    a.axhspan(0,c[0],color=blue,alpha=.13)
    a.set(xlim=(-1,1),xticks=x,ylim=(-.05,2.1),xlabel=r"$E$",ylabel=r"$A(E)$")
    a.legend(loc="upper center")
    b.set(xlabel=r"Threshold $c$",ylabel="Interval width",ylim=(-.06,1.22),xlim=(-.008,.208))
    save(fig,"gap-test")


def principal_value():
    fig,(a,b) = panels("Symmetric exclusion around zero", "Cancellation of the logarithms")
    x,im = inputs("kramers-kronig")
    e = np.linspace(-1,2,1201)
    y = -np.interp(e,x,im)/np.pi
    for sign,color in [(-1,green),(1,orange)]:
        keep = sign*e>=.1
        curve(a,e[keep],y[keep]/e[keep],color,fill=True)
    a.axvspan(-.1,.1,color=grey,alpha=.15)
    a.set(xlabel=r"$E$",ylabel=r"$A(E)/E$",xlim=(-1,2))
    eps = np.geomspace(1,.0001,401)
    left = np.log(eps)+1-eps
    right = np.log(2/eps)-1+eps/2
    curve(b,1/eps,left,green,r"$I_-$")
    curve(b,1/eps,right,orange,r"$I_+$")
    curve(b,1/eps,-(left+right),ink,r"$-(I_-+I_+)$","--")
    b.set(xscale="log",xlabel=r"$1/\epsilon$",ylabel="Integral",ylim=(-9,9))
    b.legend(loc="upper left",ncol=2)
    save(fig,"kramers-kronig")


def hubbard_atom():
    fig,(a,b) = panels("Imaginary-time propagator", "Equal-time limit")
    u,beta,n = inputs("hubbard-atom")
    w = z.matsubara_grid(int(n),beta,full=True)
    g = w/(w*w-(u/2)**2)
    for ax,end in [(a,beta),(b,.2)]:
        t = np.linspace(0,end,801)
        curve(ax,t,z.iw_to_tau(g,beta,t).real,orange,"Truncated sum","--")
        curve(ax,t,z.iw_to_tau(g,beta,t,m0=1).real,green,"With $M_0$")
        ax.set(xlabel=r"$\tau$",ylabel=r"$G(\tau)$",ylim=(-.62,.03))
    points(b,[0],[0],orange)
    points(b,[0],[-.5])
    b.legend(loc="upper right")
    save(fig,"hubbard-atom")


def moment_convergence():
    fig,(a,b) = panels("Forward transform", "Inverse transform at zero time")
    n,fwd,two,four = reference("moment-convergence")
    for ax,y,k,color,label in [(a,fwd,2,blue,"Linear interpolant"),
                              (b,two,3,orange,"Two moments"),(b,four,5,green,"Four moments")]:
        curve(ax,n,y[-1]*(n[-1]/n)**k,color,rf"{label}  $\propto N^{{-{k}}}$","--")
        points(ax,n,y,color)
        ax.set(xscale="log",yscale="log",xlabel=r"$N$",ylabel="Absolute error",xlim=(3.6,18))
        ax.set_xticks(n,[str(int(x)) for x in n])
        ax.minorticks_off()
    a.set_ylim(5e-4,.06)
    b.set_ylim(2e-8,.1)
    for ax in (a,b):
        ax.legend(loc="upper right")
    save(fig,"moment-convergence")


def thermal_edge():
    fig,(a,b) = panels("Fermion at a singular threshold", "Bosonic midpoint")
    beta,occ,mid,_ = reference("thermal-edge")
    _,c,omega = inputs("thermal-edge")[:,0]
    t = np.geomspace(.002,.6,151)
    edge = z.PowerBand(0,1,-.5)
    n = np.array([edge.occupation(u).real for u in t])
    curve(a,t,n,green)
    curve(a,t,n[0]*np.sqrt(t/t[0]),grey,r"$\propto\sqrt{T}$","--")
    points(a,1/beta,occ)
    a.set(xscale="log",yscale="log",xlabel="$T$",ylabel="$n(T)$")
    a.set_yticks([.02,.05,.1,.2,.4],["0.02","0.05","0.1","0.2","0.4"])
    a.tick_params(axis="y",which="minor",labelleft=False)
    a.legend()
    curve(b,t,1/np.sinh(omega/(2*t))+c,blue,"Total",fill=True)
    b.axhline(c,color=orange,ls="--",label="Static term")
    points(b,1/beta,-mid,blue)
    b.set(xscale="log",ylim=(0,1.75),xlabel="$T$",ylabel=r"$-G_B(\beta/2)$")
    b.legend(loc="upper left")
    save(fig,"thermal-edge")


def nonuniform_mesh():
    fig,axes = panels("Archived frequencies", "Same values on a uniform mesh")
    w = inputs("triqs")
    u = np.linspace(w[0],w[-1],601)
    for ax,x,color in zip(axes,[w,np.linspace(w[0],w[-1],len(w))],[green,orange]):
        curve(ax,u,.1/(u*u+.01),grey,style="--")
        y = .1/(w*w+.01)
        ax.vlines(x,0,y,color=color,lw=1.5)
        points(ax,x,y,color)
        ax.set(ylim=(0,11),xlabel=r"$\omega$",ylabel=r"$-\mathrm{Im}\,G$")
    save(fig,"triqs")


if __name__ == "__main__":
    hard_gap()
    bound_level()
    shiba()
    ionic_chain()
    bcc_peak()
    sampled()
    mixed_spectrum()
    band_shapes()
    gap_test()
    principal_value()
    hubbard_atom()
    moment_convergence()
    thermal_edge()
    nonuniform_mesh()
