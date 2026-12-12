import numpy as np
import zeleno as z

for s, v in np.loadtxt("input.dat"):
    e = np.hypot(s, v)
    g = z.Spectrum(poles=[z.Pole(-e, .5), z.Pole(e, .5)])
    row, = z.separate_bath_poles(z.bath_poles(g), [z.Pole(0, s*s)])
    if row.status == z.PoleStatus.cancelled:
        bath = 0.
    else:
        assert row.status == z.PoleStatus.resolved
        bath = row.bath.weight.real
    print(row.inverse.energy, row.inverse.weight.real, s*s, bath)
