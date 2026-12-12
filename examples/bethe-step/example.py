import numpy as np
import zeleno as z

dos = z.read_density("input.dat")
print("# sampled DOS mass", dos.moment(0).real)
for iw in z.matsubara_grid(64,32):
    sigma = .16/iw
    q = iw-sigma
    g = z.semicircle(q)
    delta = z.hybridization(q,g).value
    np.testing.assert_allclose(delta,g/4,atol=1e-14)
    weiss = 1/(iw-delta)
    np.testing.assert_allclose(z.dyson(weiss,sigma).value,g)
    sampled = z.lattice_hybridization(dos,q,3e-4).value
    print(iw.imag,g.imag,delta.imag,weiss.imag,(sampled-delta).imag)
