import numpy as np
import zeleno as z

for gap, edge, n in np.loadtxt("input.dat"):
    x = np.linspace(gap, edge, int(n)+1)
    f = x/(np.pi*np.sqrt((x+gap)*(x+edge)))
    right = z.Spectrum.from_bands([z.Band(x,f,-.5,-.5,z.Interpolation.steffen)])
    s = right + right.reflected()
    print(int(n), s.moment(0).real, s(1j).imag, s(.5).real, s(1.5).imag)
