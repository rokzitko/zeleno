import numpy as np
from zeleno import Pole, Spectrum

energy, density = np.loadtxt("input.dat").T
s = Spectrum(energy, density, [Pole(-3, 0.2), Pole(3, 0.3)])
print(s.moment(0).real, s.moment(1).real, s.occupation(0).real)
