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
n = .5-np.arctan(e/gamma)/np.pi
test = z.check_friedel(g[w == 0][0],gamma,n,0.,wide_band=True,fermi_liquid=True)
assert test.status == z.Status.passed
print("# occupied inside window", z.Spectrum(w,a).occupation(0.).real)
peak = z.central_peak(w-e,a)
print("# FWHM", peak.right-peak.left)
np.testing.assert_allclose([peak.left,peak.right],[-gamma,gamma],rtol=1e-14)
np.savetxt(sys.stdout, np.c_[w,a,g.real,g.imag])
