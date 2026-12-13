import mpmath as mp
import numpy as np

mp.mp.dps = 50
def square(w, d):
    return 2*mp.ellipk((d/w)**2)/(mp.pi*w)

rows = []
for omega, eta, n in np.loadtxt("input.dat", ndmin=2):
    w = mp.mpc(float(omega), float(eta))
    chain = 1/(mp.sqrt(w-1)*mp.sqrt(w+1))
    dispersive = 2*w*square(w*w-.5, .5)/3
    rho = [-g.imag/mp.pi for g in (chain, square(w, 1), dispersive, 1/(3*w))]
    rows.append([omega, eta, *rho])
np.savetxt("reference.dat", np.array(rows, float),
           header="omega eta chain square Lieb_dispersive Lieb_flat", fmt="%.16g")
