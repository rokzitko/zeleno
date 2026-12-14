import numpy as np
import zeleno as z

dos = z.read_density("input.dat")
freq = z.GF.frequency()
Sigma = .16/freq
band = z.Band([-1, 1], [2/np.pi]*2, left_power=.5, right_power=.5)
H = z.GF(z.Spectrum.from_bands([band]))
G = H(freq - Sigma)
Delta = .25*G
G0 = (G.inverse() + Sigma).inverse()
print("# sampled DOS mass", dos.moment(0).real)
for iw in z.matsubara_grid(64,32):
    sigma = .16/iw
    q = iw-sigma
    g, delta, weiss = G(iw), Delta(iw), G0(iw)
    np.testing.assert_allclose(g,z.semicircle(q),atol=1e-14)
    np.testing.assert_allclose(delta,z.hybridization(q,g).value,atol=2e-14)
    np.testing.assert_allclose(z.dyson(weiss,sigma).value,g)
    sampled = z.lattice_hybridization(dos,q,3e-4).value
    print(iw.imag,g.imag,delta.imag,weiss.imag,(sampled-delta).imag)
