import numpy as np
import zeleno as z


def dimer(p, m):
    return z.Spectrum(poles=[z.Pole(m-1, p), z.Pole(m+1, 1-p)])


weight, center = np.loadtxt("input.dat").T
pole = z.jackknife_bath_pole(dimer, -.5, .5, weight, center)
print(*pole.value, *pole.error, pole.covariance()[0, 1])
