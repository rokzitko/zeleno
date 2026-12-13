import numpy as np
import zeleno as z

for e, w, mass in np.loadtxt("input.dat"):
    host = z.Spectrum([1,2],[.5-mass]*2)
    band = z.Spectrum([e-w,e+w],[mass/(2*w)]*2)
    right = host + band
    s = right + right.reflected()
    inside = s.restrict(0,1)
    print(w, s.continuum_weight(-1,1).real,
          (inside.moment(2)/mass).real, -inside(e+.25j).imag)
