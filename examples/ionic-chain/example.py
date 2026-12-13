import numpy as np
import zeleno as z

for m, n in np.loadtxt("input.dat", ndmin=2):
    b = np.hypot(m, 1)
    x = m + (b-m)*(1-np.cos(np.linspace(0, np.pi, int(n)+1)))/2
    c = 1/(np.pi*np.sqrt(b+x))
    conduction = z.Band(x, c*np.sqrt(x+m), -.5, -.5, z.Interpolation.steffen)
    valence = z.Band(x, c/np.sqrt(x+m), .5, -.5, z.Interpolation.steffen)
    s = z.Spectrum.from_bands([conduction]) + z.Spectrum.from_bands([valence]).reflected()
    lo, hi = s.gaps()[0]
    print(m, hi-lo, s.occupation(0).real, s.moment(0).real, s.moment(1).real, s(0).real)
