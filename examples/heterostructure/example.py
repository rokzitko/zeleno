import numpy as np
import zeleno as z

right = z.Spectrum()
for gap,mass,line in np.loadtxt("input.dat"):
    edge = z.PowerBand(0,1.5,-.5,mass)
    layer = z.Spectrum.from_bands([edge.as_band()])
    right = right + layer.shifted(gap) + z.Spectrum(poles=[z.Pole(.25,line)])
s = (right + right.reflected()).merge_poles()
lines = s.only_poles()
print(len(s.bands), len(s.continuum_support()), len(lines.poles),
      s.continuum(1.75).real, lines.broadened(0,.25).real)
