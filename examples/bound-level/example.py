import numpy as np
import zeleno as z

for g, n in np.loadtxt("input.dat", ndmin=2):
    bath = z.Spectrum.from_bands([z.Band([-1,1], [g/np.pi]*2, .5, .5)])
    p, = z.bound_states(0, bath, 1, 1+g)
    line = z.Spectrum.from_poles([p])

    x = -np.cos(np.linspace(0, np.pi, int(n)+1))
    f = g/np.pi/(g*g-(2*g-1)*x*x)
    band = z.Band(x, f, .5, .5, z.Interpolation.steffen)
    local = z.Spectrum.from_bands([band]) + line + line.reflected()
    print(g, p.energy, p.weight.real, local.continuum_weight(-1,1).real,
          local.moment(0).real, local.moment(2).real)
