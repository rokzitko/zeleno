import mpmath as mp
import numpy as np

mp.mp.dps = 60
rows = []
for w,a,b in np.loadtxt("input.dat"):
    u, v = 1/mp.mpf(float(a)), 1/mp.mpf(float(b))
    y = v-u
    lost = mp.log10((abs(u)+abs(v))/abs(y))
    rows.append([w,y,lost,1+w*y,max(0,52*mp.log10(2)-lost)])
np.savetxt("reference.dat", np.array(rows,float), fmt="%.16g",
           header="omega ImSigma log10_kappa signed_residual attainable_digits")
