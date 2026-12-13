import mpmath as mp
import numpy as np

mp.mp.dps = 45
rows = []
for width in np.loadtxt("input.dat", ndmin=1):
    h = mp.mpf(width)
    l = mp.log(8/h)
    rho = 2/mp.pi**3*(l*l-mp.pi**2/4)
    mean = rho+4/mp.pi**3*(l+1)
    # Full nearest-neighbor lattice: approach the upper rim.
    w = h+mp.mpc(0,"1e-35")
    g = (2/mp.pi*mp.ellipk((1-mp.sqrt(1-1/w**2))/2))**2/w
    print("# h, relative DOS error", width, float(1+mp.pi*rho/g.imag))
    rows.append([h, rho, 2*h*mean, mean])
np.savetxt("reference.dat", np.array(rows, float),
           header="h asymptotic_DOS integrated_weight mean_DOS", fmt="%.16g")
