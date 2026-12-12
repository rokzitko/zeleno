import numpy as np
import zeleno as z

dos = z.read_density("input.dat")
pole, = z.bath_poles(dos)
isolated = z.bath_pole(dos, -.5, .5)
np.testing.assert_allclose(isolated.weight, pole.weight)
variance = dos.moment_about(2, dos.moment(1).real).real
print(pole.energy, pole.weight.real, variance-pole.weight.real)
