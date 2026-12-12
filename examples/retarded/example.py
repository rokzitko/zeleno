import sys
import numpy as np
import zeleno as z

s = z.read_density("input.dat")
w = np.arange(-256,385)/128
g = s(w)
a = np.interp(w, s.grid, np.real(s.density), left=0, right=0)
np.testing.assert_allclose(-g.imag/np.pi, a, atol=1e-14)
np.savetxt(sys.stdout, np.c_[w,a,g.real,g.imag])
