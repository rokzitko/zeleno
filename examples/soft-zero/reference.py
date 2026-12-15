import mpmath as mp
import numpy as np

mp.mp.dps = 45
rows = []
for r, eta in np.loadtxt("input.dat"):
    h = mp.mpf(str(eta))
    y = (r+1)*mp.quad(lambda x: x**r*h/(x*x+h*h), [0,h,1])
    rows.append([r, max(0,(r-1)/(r+1)), (r+1)/(r+3), float(h/y-h*h)])
np.savetxt("reference.dat",rows,header="r residue M0(Delta) apparent_weight",fmt="%.16g")
