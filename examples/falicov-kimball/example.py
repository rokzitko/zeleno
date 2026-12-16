import numpy as np
import zeleno as z

h = z.GF(z.Spectrum.from_bands([
    z.Band([-1,1],[2/np.pi]*2,left_power=.5,right_power=.5)]))
for u, eta in np.loadtxt("input.dat"):
    lo, hi = 0., 2.
    for _ in range(60):
        y = (lo+hi)/2
        sigma = (u/2)**2/(1j*(eta+y/4))
        g = h(1j*eta-sigma)
        if -g.imag > y:
            lo = y
        else:
            hi = y
    bath = z.hybridization(1j*eta-sigma,g)
    assert abs(bath.value-g/4) < 1e-12
    print(u,eta,y,-eta*sigma.imag,-bath.value.imag)
