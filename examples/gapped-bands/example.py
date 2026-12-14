import numpy as np
import zeleno as z

dos = z.read_density("input.dat")
pole, = z.bath_poles(dos)
isolated = z.bath_pole(dos, -.5, .5)
np.testing.assert_allclose(isolated.weight, pole.weight)
variance = dos.moment_about(2, dos.moment(1).real).real
delta = z.GF.frequency() - z.GF(dos).inverse()
bath = delta.decompose(np.linspace(-2, 2, 4097))
np.testing.assert_allclose(bath.spectrum.moment(0), variance, atol=2e-5)
print("# integrated bath", bath.spectrum.moment(0).real)
print(pole.energy, pole.weight.real, variance-pole.weight.real)
