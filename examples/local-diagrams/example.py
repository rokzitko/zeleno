import numpy as np
import zeleno as z

for e, u, omega, t in np.loadtxt("input.dat"):
    a = z.Spectrum.from_poles([z.Pole(e,1)])
    b = z.Spectrum.from_poles([z.Pole(omega,1),z.Pole(-omega,-1)])
    ph = z.particle_hole(a,a,t)
    pp = z.particle_pair(a,a,t)
    sigma = z.second_order(a,a,a,u,t)
    mixed = z.fermion_boson(a,b,t)
    g = z.GF(a)
    assert not ph.spectrum.poles
    assert abs(z.bubble(g,g,1/t)-ph.static_weight/t) < 1e-12
    print(t,ph.static_weight.real,pp.spectrum.moment(0).real,
          sigma.moment(0).real,*(p.weight.real for p in mixed.poles))
