import sys
import numpy as np
import zeleno as z

w, re, im = np.loadtxt("input.dat").T
g = z.matsubara_values(w, re+1j*im, 8, layout=z.MatsubaraLayout.positive_conjugate)
tau = np.linspace(0,8,257)
gt = z.iw_to_tau(g, 8, tau, m0=1, m1=.5)
raw = z.iw_to_tau(g, 8, tau)
back = z.tau_to_iw(tau,gt,np.arange(8))
error = np.max(abs(back-g[len(w):len(w)+8]))
print("# maximum return error", error)
if error > 5e-5:
    raise ValueError("Check frequency layout, moments and time mesh")
np.savetxt(sys.stdout, np.c_[tau,gt.real,raw.real,gt.real+np.exp(-tau/2)/(1+np.exp(-4))])
