import numpy as np
import zeleno as z

energy, density = np.loadtxt("input.dat").T
dos = z.Spectrum(energy, density)
pole, = z.bath_poles(dos)
variance = dos.moment_about(2, dos.moment(1).real).real
print(pole.energy, pole.weight.real, variance-pole.weight.real)
