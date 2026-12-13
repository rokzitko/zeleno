import numpy as np
import zeleno as z

c = 2/np.pi**3
l = np.log(8)
positive = z.Spectrum.from_bands([
    z.Band([0,1], [c]*2, left_log=2),
    z.Band([0,1], [2*c*l]*2, left_log=1),
    z.Band([0,1], [c*(l*l-np.pi**2/4)]*2)])
peak = (positive + positive.reflected()).restrict(-.01, .01)
for h in np.loadtxt("input.dat", ndmin=1):
    weight = peak.weight(-h, h).real
    print(h, peak.continuum(h).real, weight, weight/(2*h))
