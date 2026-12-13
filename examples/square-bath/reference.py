import mpmath as mp
import numpy as np

mp.mp.dps = 50
rows = []
for w in np.loadtxt("input.dat", ndmin=1):
    x = mp.mpf(w)
    g = 2/mp.pi*(mp.sign(x)*mp.ellipk(x*x)-1j*mp.ellipk(1-x*x))
    rows.append([w, -g.imag/mp.pi, g.real, (1/g).imag])
np.savetxt("reference.dat", np.array(rows, float),
           header="omega DOS Re_G minus_Im_Delta", fmt="%.16g")
