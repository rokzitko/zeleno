import numpy as np
import zeleno as z

right = z.Spectrum([1,2],[.5,.5])
host = right+right.reflected()
lines = z.Spectrum.from_poles([z.Pole(-.5,.4),z.Pole(1,.6)])
for eta, count in np.loadtxt("input.dat"):
    w = 1j*eta
    g = 1/(w-host(w))
    b = z.spectral_bounds([eta],[g],1.,isolated=True)
    iw = z.matsubara_grid(int(count),beta=8)
    n = z.occupation_bounds(lines(iw),8,.7,first_moment=.4)
    assert b.pole[0] <= 2/3 <= b.pole[1]
    assert n[0] <= lines.occupation(.125).real <= n[1]
    print(eta,*b.pole,int(count),*n)
