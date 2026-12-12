import sys
import numpy as np
import zeleno as z

s = z.read_density("input.dat")
u = np.linspace(0,1,129)
curves = [u]
for beta in (4.,16.):
    g = s.imaginary_time(u*beta,beta)
    if z.diagnose_jump(g[0],g[-1],1.)[0].status != z.Status.passed:
        raise ValueError("Wrong endpoint discontinuity")
    np.testing.assert_allclose(-g[-1], s.occupation(1/beta))
    curves.append(g.real)
np.savetxt(sys.stdout, np.column_stack(curves))
