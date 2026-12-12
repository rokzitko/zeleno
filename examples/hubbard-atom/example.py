import numpy as np
from zeleno import Pole, Spectrum, iw_to_tau, matsubara

u, beta, count = np.loadtxt("input.dat")
s = Spectrum(poles=[Pole(-u/2, 0.5), Pole(u/2, 0.5)])
g = [s(1j*matsubara(n, beta)) for n in range(-int(count), int(count))]
print(g[int(count)].imag, s.imaginary_time(beta/2, beta).real,
      iw_to_tau(g, beta, 0, m0=1).real)
