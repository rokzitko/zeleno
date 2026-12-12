import numpy as np
from zeleno import Spectrum, kramers_kronig

energy, imaginary = np.loadtxt("input.dat").T
re = kramers_kronig(energy, imaginary, [0.0])[0]
s = Spectrum.from_imaginary_part(energy, imaginary)
np.testing.assert_allclose(s(0.).real, re, atol=1e-14)
print(re)
