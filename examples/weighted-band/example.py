import numpy as np
from zeleno import Interpolation, Spectrum

e, a = np.loadtxt("input.dat").T
s = Spectrum.from_density(e, a, interpolation=Interpolation.steffen)
z = 1e14
tail = s.tail(5j, 8)
print(s.moment(0).real, s.moment(2).real, (z*z*s.weighted(z, 1)).real)
print(s(1j).imag, tail.value.imag, tail.truncation_bound)
centered = s.weighted_about(1j, 1, .5)
print("# H1 about 0.5:", centered)
