import sys
import numpy as np
import zeleno as z

s = z.read_density("input.dat")
iw = z.matsubara_grid(64, beta=16.)
g = s(iw)
np.savetxt(sys.stdout, np.c_[iw.imag,g.real,g.imag,(iw*g).real])
