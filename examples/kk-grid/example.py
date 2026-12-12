import sys
import numpy as np
import zeleno as z

x, y = np.loadtxt("input.dat").T
inside = abs(x) <= 1
w = x[inside]
short = z.kramers_kronig(w, y[inside], w, endpoint=z.KKEndpoint.subtracted)
wide = z.kramers_kronig(x, y, w)
exact = (1/(w-.25+.5j)).real
np.savetxt(sys.stdout, np.c_[w,short,wide,short-exact,wide-exact])
