import numpy as np

g, n = np.loadtxt("input.dat", ndmin=2).T
q = 2*g-1
np.savetxt("reference.dat", np.c_[g, g/np.sqrt(q), (g-1)/q, 1/q, np.ones_like(g), g/2],
           header="g E_positive Z_positive continuum M0 M2", fmt="%.16g")
