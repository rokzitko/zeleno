import numpy as np
import zeleno as z


def zero_level(t, tau, v, initial):
    real = np.full((len(t),len(t)),.5j*v*v)
    mixed = np.full((len(t),len(tau)),.5j*v*initial)
    jump = .5j*initial**2
    vertical = np.where(tau[:,None] >= tau[None,:],-jump,jump)
    b = z.ImaginaryBranch(tau,mixed,-mixed.T,vertical,[jump]*len(tau))
    return z.Contour(z.Keldysh(t,real,-real),b)


for ui, uf, beta, end, steps in np.loadtxt("input.dat"):
    n = int(steps)
    t, tau = np.linspace(0,end,n+1), np.linspace(0,beta,n+1)
    g = zero_level(t,tau,1.,1.)
    sigma = zero_level(t,tau,uf/2,ui/2)
    full = z.contour_dyson(g,sigma)
    free = z.contour_dyson(z.Contour(g.real),z.Contour(sigma.real))
    f = z.fermi(ui/2,1/beta)
    a = np.exp(-.5j*uf*end)
    exact = .5j*(f*a+(1-f)*a.conjugate())
    print(n, abs(full.real(z.Component.lesser,n,0)-exact),
          abs(free.real(z.Component.lesser,n,0)-exact))
