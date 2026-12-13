import mpmath as mp
import numpy as np

mp.mp.dps = 50
rows = []
for energy, n in np.loadtxt("input.dat", ndmin=2):
    x = mp.mpf(float(energy))
    rows.append([x, 2*mp.ellipk(1-x*x)/mp.pi**2, 2*mp.log(4/x)/mp.pi**2])
np.savetxt("reference.dat", np.array(rows, float), header="x D*rho leading_log", fmt="%.16g")
