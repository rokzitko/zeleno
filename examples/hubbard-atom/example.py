import numpy as np
from zeleno import GF, Pole, Spectrum, iw_to_tau, matsubara_grid, matsubara_values, MatsubaraLayout

u, beta, count = np.loadtxt("input.dat")
s = Spectrum(poles=[Pole(-u/2, 0.5), Pole(u/2, 0.5)])
G = GF(s)
Sigma = GF.frequency() - G.inverse()
pole, = Sigma.decompose().spectrum.poles
np.testing.assert_allclose([pole.energy, pole.weight], [0, u*u/4])
print("# self-energy residue", pole.weight.real)
iw = matsubara_grid(int(count), beta)
g = matsubara_values(np.imag(iw), [s(v) for v in iw], beta,
                     layout=MatsubaraLayout.positive_conjugate)
print(g[int(count)].imag, s.imaginary_time(beta/2, beta).real,
      iw_to_tau(g, beta, 0, m0=1).real)
