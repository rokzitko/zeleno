import numpy as np

t = np.linspace(0,8,257)
iw = 1j*np.pi*(2*np.arange(64)+1)/8
phase = np.exp(-t[:,None]*iw)/4
raw = (phase @ (1/(iw-.5))).real
tail = (phase @ (1/iw+.5/iw**2)).real
gt = raw-tail-.5+.25*(t-4)
np.savetxt("reference.dat", np.c_[t,gt,raw,gt+np.exp(-t/2)/(1+np.exp(-4))],
           header="tau G raw error", fmt="%.16g")
