import numpy as np
import zeleno as z

for e,w in np.loadtxt("input.dat"):
    positive = z.Spectrum([e-w,e+w],[.05/w]*2)
    host = z.Spectrum([1,2],[.4,.4])
    right = host + positive
    s = right + right.reflected()
    gap = next((b-a for a,b in s.gaps() if a < 0 < b), 0.)
    print(w, len(s.support()), gap, s.continuum(0).real, s.weight(-1,1).real)
