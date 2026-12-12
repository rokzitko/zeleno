import sys
import numpy as np
import zeleno as z

e, gamma = np.loadtxt("input.dat")
if gamma <= 0:
    raise ValueError("Expected positive damping")
w = np.arange(-256,257)/128
level = z.Spectrum.from_poles([z.Pole(e,1)])
g = level(w+1j*gamma)
a = -g.imag/np.pi
print("# occupied inside window", z.Spectrum(w,a).occupation(0.).real)
np.savetxt(sys.stdout, np.c_[w,a,g.real,g.imag])
