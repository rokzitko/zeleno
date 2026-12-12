import numpy as np

u = np.linspace(0,1,129)
x, w = np.polynomial.legendre.leggauss(128)
e = .5+1.5*x
def curve(beta):
    return -np.exp(-beta*u[:,None]*e) @ (w/2/(1+np.exp(-beta*e)))

np.savetxt("reference.dat", np.c_[u,curve(4),curve(16)],
           header="tau/beta G4 G16", fmt="%.16g")
