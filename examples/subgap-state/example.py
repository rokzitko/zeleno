import numpy as np
import zeleno as z

t, u, n = np.loadtxt("input.dat")
a, b = u-t, u+t
x = np.linspace(a, b, int(n)+1)
f = np.sqrt((x+a)*(b+x))/(2*np.pi*x)
band = z.Band(x, f, .5, .5, z.Interpolation.steffen)
right = z.Spectrum.from_bands([band])
bath = right + right.reflected()
states = z.bound_states(0, bath, -a, a)
local = bath*(1/u**2) + z.Spectrum.from_poles(states)
lo, hi = local.continuum_gaps()[0]
p, = local.poles_in(lo, hi)
print(p.energy, local.pole_weight(lo,hi).real,
      local.without_poles().moment(0).real, local.moment(0).real)
