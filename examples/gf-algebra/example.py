import numpy as np
import zeleno as zl

ed, eb, v2 = np.loadtxt("input.dat")
z = zl.GF.frequency()
delta = v2/(z-eb)
G = (z-ed-delta).inverse()
local = G.decompose()
bath = z-ed-local.inverse()
tail = bath.high_frequency(1)
real = G.to_real([-1, 0, 1], eta=.125)
iw = G.to_iw(4, beta=8)
np.testing.assert_allclose(iw.values[4], G(1j*np.pi/8))
np.testing.assert_allclose(real.values[1], local(.125j))
for p in local.spectrum.poles:
    print(p.energy, p.weight.real)
p, = bath.decompose().spectrum.poles
print(p.energy, p.weight.real)
print("# high-frequency bath weight", tail[2].real)
