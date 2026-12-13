import numpy as np
import zeleno as z

def square(w, d, n):
    k = np.pi*(np.arange(n)+.5)/n
    return sum(z.chain(v, d/2) for v in w + (d/2)*np.cos(k))/n

flat = z.Spectrum.from_poles([z.Pole(0, 1/3)])
for omega, eta, n in np.loadtxt("input.dat", ndmin=2):
    w = omega + 1j*eta
    sq = square(w, 1, n)
    dispersive = (2*w/3)*square(w*w-.5, .5, n)
    values = np.array([z.chain(w), sq, dispersive, flat(w)])
    print(omega, eta, *(-values.imag/np.pi))
