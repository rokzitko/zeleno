"""Reproduce the spectral maps, unbroadened cuts and lattice DOS in the introduction."""
from io import StringIO
import runpy
import subprocess
import sys
from plot_common import plt, root, green, orange, blue, ink, spectrum, save, panels, curve, points, reference
from matplotlib.colors import LinearSegmentedColormap, LogNorm
import numpy as np
import zeleno as z


def spectral_map():
    # Full resolvents at a common display width. The wide-band Shiba map
    # includes the continuum outside the observation window of the example.
    eta = .0125
    w = np.linspace(-2, 2, 1001)[:,None] + 1j*eta
    g = np.linspace(0, 3, 701)
    delta = g*np.array([z.semicircle(v) for v in w[:,0]])[:,None]/2
    level = 1/(w-delta)

    alpha = np.linspace(0, 2, 701)
    shiba = 0
    for sign in (-1, 1):
        host = -(w+sign)/np.sqrt(1-w*w)
        shiba += .5*host/(1-(alpha*host)**2)

    m = np.linspace(0, 1.5, 701)
    b = np.hypot(m, 1)
    ionic = w/(np.sqrt(w-m)*np.sqrt(w+m)*np.sqrt(w-b)*np.sqrt(w+b))

    panels = [(level, "Resonant level", r"Coupling  $g$", [0,1,2,3]),
              (shiba, "Yu–Shiba–Rusinov", r"Exchange  $\alpha$", [0,.5,1,1.5,2]),
              (ionic, "Ionic chain", r"Staggering  $m$", [0,.5,1,1.5])]
    bg, white = "#09182b", "#f0f8fc"
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.55), facecolor=bg, sharey=True)
    fig.subplots_adjust(left=.077, right=.89, top=.855, bottom=.197, wspace=.14)
    for ax, (gf, title, label, ticks) in zip(axes, panels):
        rho = -gf.imag/np.pi
        assert np.all(rho > 0)
        dx = ticks[-1]/(rho.shape[1]-1)
        dy = 4/(rho.shape[0]-1)
        im = ax.imshow(rho, origin="lower", aspect="auto", extent=(-dx/2,ticks[-1]+dx/2,-2-dy/2,2+dy/2),
                       cmap=spectrum, norm=LogNorm(.001, 32))
        ax.set_title(title, color=white, pad=10)
        ax.set_xticks(ticks, [f"{v:g}" for v in ticks])
        ax.set_yticks([-2,-1,0,1,2])
        ax.set_xlabel(label, color=white)
        ax.tick_params(colors=white, length=3)
        ax.spines[:].set(visible=True, color="#55647d", linewidth=.65)
    axes[0].set_ylabel(r"$\omega$", rotation=0, labelpad=8, color=white, fontsize=14)
    cb = fig.colorbar(im, cax=fig.add_axes([.917,.197,.014,.658]), ticks=[.01,.1,1,10])
    cb.ax.set_yticklabels(["0.01","0.1","1","10"])
    cb.ax.set_title(r"$A_\eta$", color=white, pad=10)
    cb.ax.tick_params(colors=white, length=3, which="both")
    cb.outline.set_visible(False)
    save(fig, "spectral-map")


def sharp_lines():
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 2.45), sharey=True)
    fig.subplots_adjust(left=.087, right=.976, top=.814, bottom=.21, wspace=.12)
    g, energy, weight, *_ = np.loadtxt(root/"examples/bound-level/reference.dat")[-1]
    alpha, e, residue, *_ = np.loadtxt(root/"examples/shiba/reference.dat")[0]
    x = np.linspace(-1, 1, 1201)
    level = g*np.sqrt(1-x*x)/(np.pi*(g*g-(2*g-1)*x*x))
    v = np.linspace(1, 2, 1201)
    shiba = np.sqrt(v*v-1)/(2*np.pi)*(1/(v-1+alpha**2*(v+1))+1/(v+1+alpha**2*(v-1)))
    for ax, title, eps, mass, bands in [
            (axes[0], rf"Resonant level  ·  $g={g}$", energy, weight, [(x,level)]),
            (axes[1], rf"YSR  ·  $\alpha={alpha}$", e, residue/2, [(-v,shiba),(v,shiba)])]:
        ax.set_title(title, fontsize=11, pad=10)
        ax.set(xlim=(-2,2), ylim=(0,.37), xticks=[-2,-1,0,1,2], xlabel=r"$E$")
        ax.grid(axis="y", color="#e2ecef", lw=.65)
        ax.set_axisbelow(True)
        for u, density in bands:
            ax.fill_between(u, density, color="#8fe0cc", alpha=.78)
            ax.plot(u, density, lw=2, color=green)
        for pos in (-eps, eps):
            ax.annotate("", (pos,.286), (pos,0),
                        arrowprops=dict(arrowstyle="-|>", color=orange, lw=2, mutation_scale=14))
            ax.text(pos, .30, f"{mass:.3g}", ha="center", color=orange, weight="bold")
    axes[0].set_ylabel(r"Continuum  $A_c(E)$")
    save(fig, "bound-states")


def lattice_dos():
    # Match the one-dimensional momentum quadrature in examples/lattice-dos.
    n = 2048
    cosine = np.cos(np.pi*(np.arange(n)+.5)/n)
    def square(w, d):
        return sum(z.chain(u, d/2) for u in w + (d/2)*cosine)/n

    k = np.linspace(0, np.pi, 251)
    path = np.r_[k, k+np.pi, np.pi*2+k*np.sqrt(2)]/np.pi
    sq = np.r_[1+np.cos(k), -1+np.cos(k), -2*np.cos(k)]/2
    lieb = np.sqrt((1+sq)/2)
    models = [("Chain", "#076c95", k/np.pi, [-np.cos(k)], lambda w: z.chain(w)),
              ("Square", green, path, [-sq], lambda w: square(w, 1)),
              ("Lieb", "#7849ae", path, [-lieb,lieb], lambda w: 2*w*square(w*w-.5, .5)/3)]
    fig, axes = plt.subplots(3, 3, figsize=(8.4, 5.2), width_ratios=[1, 2.2, 2.85])
    fig.subplots_adjust(left=.026, right=.973, top=.89, bottom=.088, wspace=.26, hspace=.45)
    axes[0,1].set_title("Dispersion", pad=12)
    axes[0,2].set_title("Density of states", pad=12)
    energy = np.linspace(-1.16, 1.16, 581)
    for row, (name, color, coord, bands, gf) in enumerate(models):
        graph, band, dos = axes[row]
        graph.axis("off")
        graph.set_aspect("equal")
        graph.set(xlim=(-.5,4.5), ylim=(-2.1,1.6))
        graph.text(2, -1.99, name, weight="bold", color=color, ha="center", fontsize=11)
        for y in ([0] if row == 0 else [-1,0,1]):
            graph.plot([0,4], [y,y], color=color, lw=1.2)
            graph.scatter(range(5), [y]*5, s=22, color=color, zorder=3)
            if row == 2:
                graph.scatter(np.arange(4)+.5, [y]*4, s=16, color=orange, zorder=3)
        if row:
            for x in range(5):
                graph.plot([x,x], [-1,1], color=color, lw=1.2)
                if row == 2:
                    graph.scatter([x,x], [-.5,.5], s=16, color=orange, zorder=3)
        band.set(xlim=(0,coord[-1]), ylim=(-1.16,1.16), yticks=[-1,0,1], ylabel=r"$E/D$")
        if row == 0:
            band.set_xticks([0,1], [r"$0$",r"$\pi$"])
        else:
            band.set_xticks([0,1,2,path[-1]], [r"$\Gamma$","X","M",r"$\Gamma$"])
        band.grid(axis="x", color="#dbe6eb")
        dos.set(xlim=(0,2), ylim=(-1.16,1.16), xticks=[0,.5,1,1.5,2], yticks=[])
        for ax in (band, dos):
            for y in [-1,0,1]:
                ax.axhline(y, color="#dbe6eb", lw=.8, zorder=0)
        for dispersion in bands:
            band.plot(coord, dispersion, lw=2.3, color=color)
        for eta in (.01,.04):
            rho = np.array([-gf(v).imag/np.pi for v in energy+1j*eta])
            assert 0 < rho.min() and rho.max() < dos.get_xlim()[1]
            if eta == .01:
                dos.fill_betweenx(energy, rho, color=color, alpha=.19)
            dos.plot(rho, energy, "-" if eta == .01 else "--", color=color if eta == .01 else ink,
                     lw=1.9 if eta == .01 else 1.2, label=rf"$\eta/D={eta}$")
        if row == 2:
            band.axhline(0, lw=2.4, color=orange)
            dos.annotate("", (1.51,0), (0,0), arrowprops=dict(arrowstyle="-|>", color=orange, lw=2))
            dos.text(1.47,.14, "area 1/3", ha="right", color=orange, weight="bold")
    axes[0,2].legend(frameon=False, loc="center right", fontsize=9)
    axes[-1,2].set_xlabel(r"$D\,\rho_\eta(\omega)$", labelpad=1)
    save(fig, "lattice-dos")


def saddle():
    # Plot the actual zero-width band integrals against the asymptote.
    output = subprocess.check_output([sys.executable, "example.py"], text=True,
                                     cwd=root/"examples/square-saddle")
    x, rho, log = np.loadtxt(StringIO(output)).T
    fig, (bz, dos) = plt.subplots(1, 2, figsize=(8.4, 3.25), width_ratios=[1, 1.36])
    fig.subplots_adjust(left=.085, right=.965, top=.856, bottom=.185, wspace=.44)
    k = np.linspace(-1.25, 1.25, 601)
    c = np.cos(np.pi*k)
    energy = -(c[:,None]+c[None,:])/2
    cmap = LinearSegmentedColormap.from_list("saddle", ["#22c1b0","#154d7c","#0b1930","#ac3963","#ffba52"])
    im = bz.imshow(energy, extent=(-1.25,1.25,-1.25,1.25), origin="lower", cmap=cmap)
    bz.contour(k, k, energy, levels=np.arange(-.9,1,.1), colors="white", alpha=.35,
               linewidths=.6, linestyles="solid")
    bz.contour(k, k, energy, levels=[0], colors="white", linewidths=1.5)
    bz.scatter([-1,1,0,0], [0,0,-1,1], color="#ffca55", edgecolor=ink, s=44, zorder=3)
    bz.set(xlabel=r"$k_x/\pi$", ylabel=r"$k_y/\pi$", xticks=[-1,0,1], yticks=[-1,0,1])
    cb = fig.colorbar(im, ax=bz, pad=.04, fraction=.05, ticks=[-1,0,1])
    cb.ax.set_title(r"$E/D$", fontsize=10)
    bz.set_title("Square lattice", fontsize=11, pad=12)

    dos.plot(1/x, log, color=green, lw=2, label=r"$(2/\pi^2)\log(4D/|E|)$")
    dos.scatter(1/x, rho, color=orange, edgecolor="white", s=54, zorder=3, label="Band integral")
    dos.set(xscale="log", xlabel=r"$D/|E|$", ylabel=r"$D\,\rho(E)$",
            xlim=(1,3e8), ylim=(0,4.4), xticks=10.**np.arange(0,9,2))
    dos.set_title("Approaching the saddle", fontsize=11, pad=12)
    dos.grid(color="#e0e9ee", lw=.65)
    dos.legend(frameon=False, loc="upper left", fontsize=9)
    save(fig, "square-saddle")


def square_bath():
    # The same energy-domain spectrum as in the example, at plot resolution.
    dos = runpy.run_path(root/"examples/square-bath/example.py")["square"](128)
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 2.85))
    fig.subplots_adjust(left=.065, right=.985, bottom=.205, top=.82, wspace=.34)
    x = np.geomspace(.5, 1e-8, 160)
    g = dos(x)
    rho = -g.imag/np.pi
    gamma = np.array([-z.hybridization(w,v).value.imag for w,v in zip(x,g)])
    w, density, re, damping = np.loadtxt(root/"examples/square-bath/reference.dat").T
    for ax, y, ref, color, title, ymax in [
            (axes[0], rho, density, green, r"Local DOS   $D\rho$", 4.3),
            (axes[1], gamma, damping, orange, r"Bath   $-\mathrm{Im}\,\Delta/D$", .5)]:
        ax.set(xscale="log", xlim=(1,2e8), ylim=(0,ymax), xlabel=r"$D/|\omega|$",
               xticks=10.**np.arange(0,9,2))
        ax.set_title(title, fontsize=11, pad=10)
        ax.fill_between(1/x, y, color=color, alpha=.12)
        ax.plot(1/x, y, color=color, lw=2.2)
        ax.scatter(1/w[w>0], ref[w>0], color=color, edgecolor="white", zorder=3)
    ax = axes[2]
    x = np.linspace(1e-8, .9, 100)
    ax.set_title(r"Dispersion   $D\,\mathrm{Re}\,G$", fontsize=11, pad=10)
    ax.set(xlim=(-1,1), ylim=(-1.6,1.6), xticks=[-1,0,1], xlabel=r"$\omega/D$")
    ax.axvline(0, color="#92a9b5", ls=":", lw=1.2)
    for sign in (-1,1):
        ax.plot(sign*x, dos(sign*x).real, color=ink, lw=2.2)
    ax.scatter(w, re, color=ink, edgecolor="white", zorder=3)
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e0e9ee", lw=.65)
    save(fig, "square-bath")


def lieb_flat():
    dos = runpy.run_path(root/"examples/lieb-flat/example.py")["lieb"](96)
    fig, (ax, tau) = plt.subplots(1, 2, figsize=(8.4, 3.05))
    fig.subplots_adjust(left=.078, right=.978, bottom=.195, top=.844, wspace=.36)
    ax.set_title("Two saddles and a flat band", fontsize=11, pad=10)
    v = 1/np.sqrt(2)
    for a,b in [(-1,-v),(-v,v),(v,1)]:
        x = a+(b-a)*np.sin(np.linspace(0,np.pi/2,501))**2
        x = x[np.abs(np.abs(x)-v) > 1e-12]
        y = [dos.continuum(e).real for e in x]
        ax.fill_between(x,y,color=green,alpha=.16)
        ax.plot(x,y,color=green,lw=2)
    ax.annotate("", (0,1.35), (0,0), arrowprops=dict(arrowstyle="-|>", color=orange, lw=2.2))
    ax.text(0,1.39,"area 1/3",color=orange,ha="center",weight="bold")
    ax.set(xlim=(-1,1), ylim=(0,1.63), xticks=[-1,-v,0,v,1], xlabel=r"$E/D$", ylabel=r"$D\,\rho_c(E)$")
    ax.set_xticklabels(["−1",r"$-1/\sqrt{2}$","0",r"$1/\sqrt{2}$","1"])
    tau.set_title("Imaginary-time midpoint", fontsize=11, pad=10)
    t = np.geomspace(.0025,.25,80)
    full = np.array([-dos.imaginary_time(.5/u,1/u).real for u in t])
    ref, mobile, total, _ = np.loadtxt(root/"examples/lieb-flat/reference.dat").T
    tau.axhline(1/6, color=orange, ls="--", lw=1.45)
    tau.text(.003,.14,"flat band: 1/6", color=orange, weight="bold", fontsize=9)
    for y, points, color, label in [(full,total,ink,"All bands"),(full-1/6,mobile,green,"Dispersive")]:
        tau.plot(t,y,color=color,lw=2.2,label=label)
        tau.scatter(ref,points,color=color,edgecolor="white",zorder=3)
    tau.set(xscale="log", xlim=(.002,.3), ylim=(-.01,.36),
            xlabel=r"$T/D$", ylabel=r"$-G(\beta/2)$")
    tau.legend(frameon=False, loc="upper left", fontsize=9)
    for panel in (ax,tau):
        panel.set_axisbelow(True)
        panel.grid(axis="y",color="#e0e9ee",lw=.65)
    save(fig, "lieb-flat")


def power_laws():
    power_law = runpy.run_path(root/"examples/power-law/example.py")["power_law"]
    models = [(-.5, orange, "o", r"Divergence  $r=-1/2$"),
              (0., blue, "s", r"Metal  $r=0$"),
              (.5, green, "^", r"Pseudogap  $r=1/2$")]
    fig, axes = panels(*(title for _,_,_,title in models))
    eta = .08
    w = np.linspace(-1.25, 1.25, 501)
    for ax, (r, color, _, _) in zip(axes, models):
        dos = power_law(r)
        # Draw the two branches separately, leaving the divergence open.
        x = np.linspace(0, 1, 501)**2
        if r < 0:
            x = x[1:]
        rho = [dos.continuum(e).real for e in x]
        ax.fill_between(np.r_[-x[::-1],x], np.r_[rho[::-1],rho], color=color, alpha=.19, lw=0)
        for sign in (-1, 1):
            curve(ax, sign*np.r_[x,1], np.r_[rho,0], color, label=r"$\eta=0$" if sign == 1 else None)
        curve(ax, w, -dos(w+1j*eta).imag/np.pi, ink, rf"$\eta/D={eta}$", "--")
        ax.set(xlim=(-1.25,1.25), ylim=(0,1.35), yticks=[0,.4,.8,1.2], xticks=[-1,0,1],
               xlabel=r"$\omega/D$")
    axes[0].set_ylabel(r"$D\,\rho_\eta(\omega)$")
    axes[1].legend(loc="upper center")
    save(fig, "power-dos")

    fig, axes = plt.subplots(2, 2, figsize=(8.4, 5.4))
    fig.subplots_adjust(left=.105, right=.98, bottom=.1, top=.84, wspace=.34, hspace=.66)
    labels = [("Integrated weight", r"$h/D$", r"$W(h)$"),
              ("DOS at the Fermi level", r"$\eta/D$", r"$D\,\rho_\eta(0)$"),
              ("Dispersive part", r"$\omega/D$", r"$D\,|\mathrm{Re}\,G^R(\omega)|$"),
              ("Absorptive part", r"$\omega/D$", r"$-D\,\mathrm{Im}\,G^R(\omega)$")]
    for ax, (title, xlabel, ylabel) in zip(axes.flat, labels):
        ax.set_title(title, fontsize=11, pad=8)
        ax.set(xscale="log", yscale="log", xlim=(6e-5,1), xlabel=xlabel, ylabel=ylabel)
        ax.grid(axis="y", color="#dce8ee", lw=.65)
        ax.set_axisbelow(True)
    exponents, x, weight, center, re, im = reference("power-law")
    u = np.geomspace(x.min(), x.max(), 160)
    for r, color, marker, title in models:
        dos = power_law(r)
        g = dos(u)
        values = ([dos.weight(-v, v).real for v in u], [dos.broadened(0, v).real for v in u],
                  np.abs(g.real), -g.imag)
        # At x=0.5 the markers would obscure the crossings of the curves.
        select = (exponents == r) & (x < .5)
        for ax, y, ref in zip(axes.flat, values, (weight, center, np.abs(re), -im)):
            curve(ax, u, y, color)
            points(ax, x[select], ref[select], color, title, marker)
    fig.legend(*axes[0,0].get_legend_handles_labels(), loc="upper center", ncols=3, fontsize=10)
    save(fig, "power-law")


spectral_map()
sharp_lines()
lattice_dos()
saddle()
square_bath()
lieb_flat()
power_laws()
