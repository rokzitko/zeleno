import numpy as np
import zeleno as z

for d, alpha, cutoff, n in np.loadtxt("input.dat", ndmin=2):
    e = d*(1-alpha**2)/(1+alpha**2)
    w = 2*alpha*d/(1+alpha**2)**2
    x = np.linspace(d,cutoff,int(n)+1)
    f = np.sqrt(x+d)/(2*np.pi)*(1/(x-d+alpha**2*(x+d)) +
                               1/(x+d+alpha**2*(x-d)))
    band = z.Spectrum.from_bands([z.Band(x,f,.5)])
    up = band + band.reflected() + z.Spectrum(poles=[z.Pole(e,w)])
    s = (.5*(up + up.reflected())).merge_poles()
    print(alpha, e, w, len(s.poles), s.pole_weight(-d,d).real, s.continuum(1.5).real)
