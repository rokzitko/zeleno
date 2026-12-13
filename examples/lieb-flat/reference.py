import mpmath as mp
import numpy as np

mp.mp.dps = 45
def midpoint(x):
    # x is a square-lattice energy. Avoid rounding the elliptic parameter to 1.
    k = mp.ellipk(1-x*x) if x > 1e-15 else mp.log(4/x)
    return 2*k/(3*mp.pi**2)*sum(mp.sech(mp.sqrt((1+s*x)/2)/(2*t)) for s in (-1,1))

rows = []
for temp in np.loadtxt("input.dat", ndmin=1):
    t = mp.mpf(temp)
    mobile = mp.quad(midpoint, [0,.5,1])
    w = mp.pi*t
    q = 1+2*w*w
    first = mp.mpf(1)/3+8*w*w*mp.ellipk(1/q**2)/(3*mp.pi*q)
    rows.append([t, mobile, mobile+mp.mpf(1)/6, first])
np.savetxt("reference.dat", np.array(rows, float),
           header="T mobile_midpoint full_midpoint minus_omega0_Im_G", fmt="%.16g")
