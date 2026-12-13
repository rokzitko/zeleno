import mpmath as mp
import numpy as np

mp.mp.dps = 50

def resolvent(r, w):
    # Infinite-band integral with the two exterior tails removed.
    tail = mp.fsum(w**(2*n+1)/(2*n+1-r) for n in range(64))
    return (1+r)*(tail - 0.5j*mp.pi*(-1j*w)**r/mp.cos(mp.pi*r/2))

scales = np.loadtxt("input.dat", ndmin=1)
rows = []
for r in (-.5, 0., .5):
    for x in map(mp.mpf, scales):
        g = resolvent(r, x)
        center = -resolvent(r, 1j*x).imag/mp.pi
        rows.append([r, x, x**(1+r), center, g.real, g.imag])
np.savetxt("reference.dat", np.array(rows, float),
           header="r x weight DOS_eta_at_zero Re_G Im_G", fmt="%.16g")
