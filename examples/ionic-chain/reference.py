import mpmath as mp
import numpy as np

mp.mp.dps = 40
rows = []
for m, n in np.loadtxt("input.dat", ndmin=2):
    def occupied(k):
        return (1-m/mp.sqrt(m*m+mp.cos(k)**2))/2
    filling = 2*mp.quad(occupied, [0, mp.pi/2])/mp.pi
    rows.append([m, 2*m, float(filling), 1, m, -1/mp.hypot(m, 1)])
np.savetxt("reference.dat", np.array(rows, float), header="m gap n_A M0 M1 ReG_A(0)", fmt="%.16g")
