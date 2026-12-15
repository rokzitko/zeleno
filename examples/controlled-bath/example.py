import numpy as np
import zeleno as z

s = z.Spectrum([-1,1],[.5,.5])
for tol in np.loadtxt("input.dat"):
    c = z.compress(s,[1j],tol,temperature=.5)
    err = abs(c.spectrum(1j)+1j*np.pi/4)
    assert err <= c.bounds[0] <= tol
    assert abs(c.spectrum.occupation(.5)-.5) <= c.occupation_bound <= tol
    print(tol,len(c.spectrum.poles),c.bounds[0],c.occupation_bound,err)
