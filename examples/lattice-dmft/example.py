import numpy as np
import zeleno as zl

bands = [zl.Band([l, r], [y, y]) for l, r, y in np.loadtxt("input.dat")]
dos = zl.Spectrum.from_bands(bands)
mu, ed = .35, dos.moment(1).real
z = zl.GF.frequency()
H = zl.GF(dos)
Sigma = .1 + .16/z
q = z + mu - Sigma
G = H(q)
Delta = q - ed - G.inverse()
G0 = (G.inverse() + Sigma).inverse()
for iw in zl.matsubara_grid(8, 16):
    g, d, w = G(iw), Delta(iw), G0(iw)
    np.testing.assert_allclose(d, zl.lattice_hybridization(dos, q(iw)).value)
    print(iw.imag, g.real, g.imag, d.real, d.imag, w.imag)
