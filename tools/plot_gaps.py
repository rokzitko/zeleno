"""Surface states, superconducting bands and Nambu matrix elements."""
import numpy as np
from plot_common import (blue, curve, field, green, grey, ink, inputs, orange,
                         panels, plt, points, pole, reference, save, violet)
from matplotlib.colors import LogNorm


def terminations():
    """Local DOS in the bulk and at the two possible ends of the same chain."""
    t,u,_ = inputs("subgap-state")
    e = np.linspace(u-t+1e-6,u+t-1e-6,4001)
    root = np.sqrt((e**2-(u-t)**2)*((u+t)**2-e**2))
    bulk = e/(np.pi*root)
    end = root/(2*np.pi*e)
    bg,white,gold = "#09182b","#eaf6ff","#ffcb63"
    fig,axes = plt.subplots(1,3,figsize=(8.4,3.15),facecolor=bg,sharey=True)
    fig.subplots_adjust(left=.085,right=.98,bottom=.18,top=.69,wspace=.14)
    for i,(ax,title,rho,color) in enumerate(zip(axes,
            ["Bulk","Strong first bond","Weak first bond"],
            [bulk,end/t**2,end/u**2],["#79beff","#55e3c9","#55e3c9"])):
        ax.set_facecolor(bg)
        ax.set_title(title,pad=39,color=white,fontsize=11)
        ax.set(xlim=(-1.75,1.75),ylim=(0,1.12),xticks=[-1,0,1],yticks=[0,.5,1])
        ax.tick_params(colors=white)
        ax.set_xlabel(r"$E/u$",color=white)
        ax.spines[:].set_color("#637c95")
        ax.grid(axis="y",color="#2d475d",lw=.7)
        for sign in (-1,1):
            ax.fill_between(sign*e/u,u*rho,color=color,alpha=.27)
            ax.plot(sign*e/u,u*rho,color=color,lw=2.2)
        # A highlighted site selects the diagonal element of the resolvent.
        n = np.arange(8)
        x = np.linspace(.09,.91,len(n))
        for j in n[:-1]:
            ax.plot(x[j:j+2],[1.14]*2,color=white,lw=3.4 if (j+i)%2 else 1,
                    transform=ax.transAxes,clip_on=False)
        ax.scatter(x,np.full(len(n),1.14),s=34,color=color,transform=ax.transAxes,clip_on=False,zorder=3)
        ax.scatter(x[3 if i==0 else 0],1.14,s=64,color=gold,edgecolor=bg,
                   transform=ax.transAxes,clip_on=False,zorder=4)
        for side in ([.01,.99] if i==0 else [.99]):
            ax.text(side,1.14,"⋯",color=white,ha="center",va="center",transform=ax.transAxes)
    axes[0].set_ylabel(r"$u A_c(E)$",color=white)
    pole(axes[-1],0,.74,rf"$Z={1-(t/u)**2:g}$",gold)
    save(fig,"chain-ends")


def end_state():
    fig,(a,b) = panels("Dimerized chain", "End-site spectrum")
    t,u,_ = inputs("subgap-state")
    n = np.arange(10)
    for j in n[:-1]:
        a.plot([j,j+1],[1.08]*2,color=ink,lw=1 if j%2==0 else 4)
    a.scatter(n,np.full_like(n,1.08,dtype=float),s=77,color=[green,blue]*5,zorder=3)
    a.text(.5,1.18,"$t$",ha="center")
    a.text(1.5,1.18,"$u$",ha="center")
    a.text(9.3,1.06,"⋯")
    weight = (1-(t/u)**2)*(t/u)**n[::2]
    a.bar(n[::2],weight,color=green,width=.57)
    points(a,n[1::2],np.zeros(5),blue)
    a.set(xlim=(-.6,10),ylim=(-.05,1.32),xticks=n,yticks=[0,.25,.5,.75],
          xlabel="Site",ylabel=r"$|\psi|^2$")
    e = np.linspace(u-t,u+t,801)
    y = np.sqrt((e**2-(u-t)**2)*((u+t)**2-e**2))/(2*np.pi*e*u*u)
    for sign in (-1,1):
        curve(b,sign*e,y,green,fill=True)
    pole(b,0,.17,rf"$Z={weight[0]:g}$")
    b.set(xlim=(-1.7,1.7),ylim=(0,.22),xlabel="$E$",ylabel=r"$A_{A,c}(E)$")
    save(fig,"subgap-state")


def bcs():
    fig,(a,b) = panels("Bogoliubov dispersion", "Local DOS per spin")
    d,edge,_ = inputs("bcs-chain")[:,0]
    k = np.linspace(0,1,601)
    xi = -np.sqrt(edge**2-d**2)*np.cos(np.pi*k)
    curve(a,k,xi,grey,"Normal","--")
    e = np.linspace(d+.0001,edge-.0001,2001)
    rho = e/(np.pi*np.sqrt((e**2-d**2)*(edge**2-e**2)))
    for sign in (-1,1):
        curve(a,k,sign*np.hypot(xi,d),green)
        curve(b,sign*e,rho,green,fill=True)
    a.legend(loc="center right")
    a.set(xlim=(0,1),ylim=(-2.2,2.2),xticks=[0,.5,1],xlabel=r"$k/\pi$",ylabel="$E$")
    b.set(xlim=(-2.3,2.3),ylim=(0,2.4),xlabel="$E$",ylabel="$A(E)$")
    b.axvspan(-d,d,color=grey,alpha=.09)
    b.annotate("",(d,.9),(-d,.9),arrowprops=dict(arrowstyle="<->",color=ink))
    b.text(0,1.07,r"$2\Delta$",ha="center")
    save(fig,"bcs-chain")


def andreev():
    fig,(a,b) = panels("Electron spectrum on the dot", "Subgap residues",height=3.1)
    d,edge,level,v2,_ = inputs("matrix-andreev")
    x = np.linspace(-1.5,1.5,601)
    w = np.linspace(-1.25,1.25,601)
    z = w[:,None]+.01j
    c = v2/(np.sqrt(d**2-z**2)*np.sqrt(edge**2-z**2))
    g = (z*(1+c)+x)/((z*(1+c))**2-x*x-(c*d)**2)
    field(a,x,w,-g.imag/np.pi,r"$A_{ee,\eta}$",norm=LogNorm(.001,32))
    a.axvline(level,ls=":",color="white",lw=1)
    energy,electron,pair = reference("matrix-andreev")
    a.scatter([level]*2,energy,edgecolor="white",facecolor="none",s=50)
    a.set(xlabel=r"Level $\epsilon_d$",ylabel=r"$\omega$")
    # A simple pole of the matrix inverse has residue adj(F)/det'(F).
    lo,hi = np.zeros_like(x),np.full_like(x,d)
    for _ in range(52):
        e = (lo+hi)/2
        c = v2/np.sqrt((d*d-e*e)*(edge**2-e**2))
        below = e*(1+c)<np.hypot(x,c*d)
        lo,hi = np.where(below,e,lo),np.where(below,hi,e)
    dc = c*e*(1/(d*d-e*e)+1/(edge**2-e**2))
    slope = 2*(e*(1+c)*(1+c+e*dc)-c*dc*d*d)
    for sign,color,label in [(1,green,"Upper"),(-1,blue,"Lower")]:
        curve(b,x,(e*(1+c)+sign*x)/slope,color,label)
    curve(b,x,c*d/slope,violet,"Anomalous (+)","--")
    for y,col in zip([*electron,pair[1]],[blue,green,violet]):
        points(b,level,y,col)
    b.set(xlabel=r"Level $\epsilon_d$",ylabel="Residue",ylim=(-.04,1.1))
    b.legend(loc="upper center",ncol=3,fontsize=8,columnspacing=.8,handlelength=1.5)
    save(fig,"matrix-andreev")


def impurity_band():
    fig,(a,b) = panels("Positive impurity band", "Approach to a discrete pole")
    center,width,mass = inputs("impurity-band")
    for e,w,m,color in zip(center,width,mass,[green,blue,violet]):
        curve(a,[e-w,e-w,e+w,e+w],[0,m/(2*w),m/(2*w),0],color,rf"$w={w:g}$",fill=True)
    a.set(xlabel="$E$",ylabel=r"$A_+(E)$",xlim=(.05,.45),ylim=(0,6.9))
    a.legend(loc="upper left",handlelength=1,fontsize=8)
    w,_,_,value = reference("impurity-band")
    x = np.geomspace(.005,.15,201)
    eta = .25
    m = mass[0]
    curve(b,x,m/eta-m/x*np.arctan(x/eta),green)
    curve(b,x,m*x*x/(3*eta**3),grey,r"$mw^2/(3\eta^3)$","--")
    points(b,w,m/eta-value)
    b.set(xscale="log",yscale="log",xlabel="$w$",ylabel=r"$m/\eta+\mathrm{Im}\,G_+(e+i\eta)$")
    b.legend(loc="upper left")
    save(fig,"impurity-band")


def closing():
    fig,axes = panels("Separated", "Touching", "Overlapping")
    for ax,(e,w),a0 in zip(axes,inputs("gap-closing").T,reference("gap-closing")[3]):
        # Stack the two exact box densities on the intervals between edges.
        edges = np.unique([-.75,-e-w,-e+w,e-w,e+w,.75])
        mid = (edges[:-1]+edges[1:])/2
        lower = .05/w*(abs(mid+e)<w)
        upper = .05/w*(abs(mid-e)<w)
        ax.stairs(lower,edges,fill=True,alpha=.78,color=blue)
        ax.stairs(lower+upper,edges,baseline=lower,fill=True,alpha=.78,color=green)
        ax.stairs(lower+upper,edges,color=ink,lw=1.6)
        points(ax,0,a0,orange)
        ax.set(xlim=(-.75,.75),ylim=(-.022,.51),xticks=[-.5,0,.5],xlabel="$E$")
        ax.text(0,.448,rf"$w={w:g}$",ha="center")
    axes[0].set_ylabel("$A(E)$")
    save(fig,"gap-closing")


def layers():
    fig,(a,b) = panels("Layer-resolved continua", "Coincident subgap lines")
    gap,mass,weight = inputs("heterostructure")
    x = np.linspace(.00001,1.5,2001)
    for j,(d,m,color) in enumerate(zip(gap,mass,[green,blue]),1):
        y = m/(2*np.sqrt(1.5*x))
        curve(a,np.r_[d+x,d+1.5],np.r_[y,0],color,f"Layer {j}",fill=True)
    for l,r in [(gap[0],gap[1]),(gap[1],gap[0]+1.5),(gap[0]+1.5,gap[1]+1.5)]:
        e = np.linspace(l+.00001,r,801)
        y = sum(m/(2*np.sqrt(1.5*(e-d))) for d,m in zip(gap,mass) if d<=l<d+1.5)
        curve(a,e,y,ink,"Sum" if l==gap[0] else None,"--")
    points(a,1.75,reference("heterostructure")[3],ink)
    a.set(xlabel="$E$",ylabel="$A_c(E)$",ylim=(0,.76),xlim=(.55,3.15))
    a.legend(loc="upper right")
    x = np.linspace(-.75,.75,401)
    eta = .25
    y = sum(weight.sum()*eta/np.pi/((x-e)**2+eta**2) for e in (-.25,.25))
    curve(b,x,y,green,fill=True)
    for e in (-.25,.25):
        pole(b,e,.22,f"{weight.sum():g}")
    points(b,0,reference("heterostructure")[4],ink)
    b.set(xlabel=r"$\omega$",ylabel=r"$A_{\rm lines,\eta}(\omega)$",ylim=(0,.28))
    save(fig,"heterostructure")


def subgap():
    fig,axes = panels("Normal component", "Anomalous component")
    lo,hi,e,w = inputs("matrix-subgap")
    for ax,anomalous in zip(axes,[False,True]):
        ax.axhline(0,color=ink,lw=.8)
        for side in (-1,1):
            sign = side if anomalous else 1
            v = sign*(1-w)/(2*(hi-lo))
            curve(ax,side*np.array([lo,lo,hi,hi]),[0,v,v,0],green if v>0 else violet,fill=True)
            pole(ax,side*e,.37*sign,f"{sign*w/2:g}")
        ax.set(xlim=(-2.25,2.25),xlabel="$E$")
    axes[0].set(ylim=(0,.55),ylabel=r"$A_{00,c}$")
    axes[1].set(ylim=(-.56,.56),ylabel=r"$A_{03,c}$")
    save(fig,"matrix-subgap")


if __name__ == "__main__":
    terminations()
    end_state()
    bcs()
    andreev()
    impurity_band()
    closing()
    layers()
    subgap()
