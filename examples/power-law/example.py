import numpy as np
import zeleno as z

def power_law(r):
    c = (1+r)/2
    right = z.Spectrum.from_bands([z.Band([0,1], [c,c], left_power=r)])
    return right + right.reflected()

if __name__ == "__main__":
    scales = np.loadtxt("input.dat", ndmin=1)
    for r in (-.5, 0., .5):
        dos = power_law(r)
        for x in scales:
            g = dos(x)
            print(r, x, dos.weight(-x, x).real, dos.broadened(0, x).real, g.real, g.imag)
