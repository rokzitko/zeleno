import numpy as np

e,beta,c = np.loadtxt("input.dat")
t = np.linspace(0,beta,513)
d = -np.cosh(e*(t-beta/2))/np.sinh(e*beta/2)
np.savetxt("reference.dat",np.c_[t,d,d-c],header="tau dynamic total",fmt="%.16g")
