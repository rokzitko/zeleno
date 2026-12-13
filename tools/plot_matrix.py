"""Orbital projections, Nambu partners and matrix Dyson equations."""
import numpy as np
import zeleno as z
from plot_common import (blue, curve, field, green, grey, ink, inputs, orange,
                         panels, points, reference, save, signed, sites, violet)
from matplotlib.patches import Rectangle


def causality():
    fig,(a,b) = panels("Damping of an orbital superposition", "Equal orbital amplitudes", height=3.1)
    rows = inputs("matrix").T
    g = rows[:,::2]+1j*rows[:,1::2]
    theta = np.linspace(0,1,301)
    phi = np.linspace(-1,1,501)
    u = np.cos(np.pi*theta[:,None]/2)
    v = np.sin(np.pi*theta[:,None]/2)*np.exp(1j*np.pi*phi)
    def expectation(f):
        m = z.damping(f)
        return (u*u*m[0,0]+abs(v)**2*m[1,1]+2*u*(m[0,1]*v).real).real
    y = expectation(g)
    field(a,phi,theta,y,r"$v^\dagger\Gamma v$",signed,vmin=-3,vmax=3)
    a.contour(phi,theta,y,levels=[0],colors="white",linewidths=1)
    a.set(xlabel=r"Phase $\phi/\pi$",ylabel=r"Mixing angle $\theta/\pi$")
    curve(b,phi,y[150],orange,"Original")
    curve(b,phi,expectation(z.project_damping(g).value)[150],green,"Projected","--")
    b.axhline(0,color=ink,lw=1)
    b.fill_between(phi,y[150],0,where=y[150]<0,color=orange,alpha=.19)
    b.set(xlabel=r"Phase $\phi/\pi$",ylabel=r"$v^\dagger\Gamma v$",ylim=(-1.2,3.3))
    b.legend(loc="upper right")
    save(fig,"matrix")


def singlet():
    fig,axes = panels("Removal  ·  $P_-$", "Addition  ·  $P_+$", "Sum over both poles",height=2.8)
    xi,d,_ = inputs("matrix-nambu")
    pair = d*np.array([[0,1],[-1,0]])
    h = np.block([[xi*np.eye(2),pair],[pair.T,-xi*np.eye(2)]])
    p = (np.eye(4)+h/np.hypot(xi,d))/2
    labels = [r"$p\uparrow$",r"$p\downarrow$",r"$h\uparrow$",r"$h\downarrow$"]
    for ax,m in zip(axes,[np.eye(4)-p,p,np.eye(4)]):
        ax.grid(False)
        ax.imshow(m,cmap=signed,vmin=-1,vmax=1)
        ax.set(xticks=range(4),yticks=range(4),xticklabels=labels,yticklabels=labels)
        ax.axhline(1.5,color="white",lw=.8)
        ax.axvline(1.5,color="white",lw=.8)
        for (i,j),val in np.ndenumerate(m):
            if val:
                ax.text(j,i,f"{val:g}",color=ink if val>.6 else "white",ha="center",va="center")
    save(fig,"matrix-nambu")


def completion():
    fig,(a,b) = panels("Density matrix at finite cutoff", "Missing bosonic midpoint weight")
    beta,compact,full,_,mid,total = reference("matrix-thermal")
    cutoff = np.geomspace(1,100,301)
    # Each omitted tail has weight 1/(4 L) in the P channel.
    curve(a,cutoff,1/(8*cutoff),violet)
    points(a,1,compact[0],violet)
    a.axhline(full[0],color=grey,ls="--")
    a.set(xscale="log",ylim=(-.01,.14),xlabel=r"Cutoff $L$",ylabel=r"$\mathrm{Im}\,n_{01}$")
    a.text(3,.096,r"$1/(8L)$",color=violet,fontsize=12)
    # Integrate only the omitted tail using u=1/E. Avoid sinh overflow at u=0.
    nodes,weights = np.polynomial.legendre.leggauss(128)
    u = (1+nodes)/2
    t = np.linspace(1,16,201)
    v = np.exp(-t[:,None]/(2*u))
    tail = (u*v/(1-v*v))@weights
    curve(b,t,tail,green)
    points(b,beta,mid-total)
    b.set(yscale="log",xlabel=r"$\beta$",ylabel=r"$B_{\rm compact}-B_{\rm full}$")
    save(fig,"matrix-thermal")


def degenerate():
    fig,(a,b) = panels("Two simultaneous zeros", "Determinant of the local propagator")
    e,r,s,t,u = inputs("matrix-poles")
    v = np.array([r+1j*s,t+1j*u])
    h = np.array([[-.31,.1+.17j],[.1-.17j,.4]])
    system = np.block([[h,v],[v.conj().T,np.diag(e)]])
    x = e[1]+np.linspace(-.04,.04,501)
    g = np.linalg.inv(x[:,None,None]*np.eye(6)-system)[:,:2,:2]
    ev = np.linalg.eigvalsh(g)
    curve(a,x,ev[:,0],blue,"Lower")
    curve(a,x,ev[:,1],green,"Upper")
    a.legend(loc="upper right")
    a.set(xlabel="$E$",ylabel="Ordered eigenvalues of $G$")
    curve(b,x,np.linalg.det(g).real,violet,fill=True)
    b.set(xlabel="$E$",ylabel=r"$\det G$")
    for ax in (a,b):
        ax.axhline(0,color=grey,lw=.8)
        ax.axvline(e[1],color=grey,lw=.8,ls=":")
        points(ax,e[1],0,orange)
    save(fig,"matrix-poles")


def coincidence():
    fig,(a,b) = panels("Choice of impurity subspace", "Inferred bath residue")
    a.add_patch(Rectangle((.057,.25),.57,.5,color=green,alpha=.12))
    sites(a,[(.51,.5),(.17,.5),(.86,.5)],[("0",ink),("1",green),("Bath",blue)],
          [(0,1,"$iJ$"),(0,2,"$V$")])
    a.text(.34,.81,"Two local orbitals",color=green,ha="center")
    j,v,_,scalar,_,matrix = reference("matrix-coincidence")
    n = np.arange(3)
    b.bar(n-.17,scalar,.32,color=ink,label="Orbital 0")
    b.bar(n+.17,matrix,.32,color=green,label="Orbitals 0 and 1")
    b.set(xticks=n,xticklabels=[f"({s:g}, {t:g})" for s,t in zip(j,v)],
          ylim=(0,.32),xlabel="$(J,V)$",ylabel="Residue at zero")
    b.legend(ncol=2,loc="upper center")
    save(fig,"matrix-coincidence")


def matrix_bath():
    fig,(a,b) = panels("Off-diagonal hybridization", "Total bath weight")
    h = np.array([[1,1+2j],[1-2j,-1]])/4
    t = np.array([[0,2j],[-2j,3]])/4
    x = np.geomspace(.04,100,401)
    delta = t@np.linalg.inv(1j*x[:,None,None]*np.eye(2)-h)@t
    w,re,im,trace = reference("matrix-bath")
    for y,vals,color,label in [(delta[:,0,1].real,re,green,"Real"),(delta[:,0,1].imag,im,blue,"Imaginary")]:
        curve(a,x,x*y,color,label)
        points(a,w[:2],vals[:2],color)
    a.set(xscale="log",ylabel=r"$\omega\Delta_{01}(i\omega)$",xlabel=r"$\omega$")
    a.legend(loc="center right")
    curve(b,x,-x*np.trace(delta,axis1=1,axis2=2).imag,green,fill=True)
    points(b,w[:2],trace[:2])
    b.axhline(trace[-1],color=grey,ls="--",label=r"$\mathrm{Tr}\,t^2=17/16$")
    b.set(xscale="log",xlabel=r"$\omega$",ylabel=r"$-\omega\,\mathrm{Im}\,\mathrm{Tr}\,\Delta$",ylim=(0,1.22))
    b.legend(loc="center right")
    save(fig,"matrix-bath")


def auxiliary():
    fig,(a,b) = panels("Coupling to one auxiliary orbital", "Induced self-energy")
    sites(a,[(.17,.23),(.83,.23),(.5,.8)],
          [("$d_0$",green),("$d_1$",green),("$a$",violet)],
          [(0,1,"0.3"),(0,2,"0.4"),(1,2,"$0.3i$")])
    w,_,_,re = reference("matrix-dyson")
    x = np.geomspace(.25,5,401)
    curve(b,x,-.12/x,blue,r"$\Sigma_{01}$")
    curve(b,x,.12/x,orange,r"$\Sigma_{10}$","--")
    points(b,w,re,blue)
    b.set(xscale="log",xlabel=r"$\omega$",ylabel=r"$\mathrm{Re}\,\Sigma_{ij}(i\omega)$")
    b.set_xticks(w,["0.5","1","2","4"])
    b.tick_params(axis="x",which="minor",labelbottom=False)
    b.legend(loc="upper right")
    save(fig,"matrix-dyson")


if __name__ == "__main__":
    causality()
    singlet()
    completion()
    degenerate()
    coincidence()
    matrix_bath()
    auxiliary()
