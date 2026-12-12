import mpmath as mp
import numpy as np

mp.mp.dps = 60
rows = []
for w,a,b in np.loadtxt("input.dat"):
    u, v = 1/mp.mpf(float(a)), 1/mp.mpf(float(b))
    y = v-u
    rows.append([w,y,mp.log10((abs(u)+abs(v))/abs(y)),1+w*y])
np.savetxt("reference.dat", np.array(rows,float), fmt="%.16g",
           header="omega ImSigma log10_kappa signed_residual")
