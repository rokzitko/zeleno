import numpy as np
import zeleno as z

dos = z.read_density("input.dat")
pole, = z.bath_poles(dos)
isolated = z.bath_pole(dos, -.5, .5)
np.testing.assert_allclose(isolated.weight, pole.weight)
variance = dos.moment_about(2, dos.moment(1).real).real
delta = z.GF.frequency() - z.GF(dos).inverse()
grid = np.linspace(-2, 2, 4097)
bath = delta.decompose(grid)
np.testing.assert_allclose(bath.spectrum.moment(0), variance, atol=2e-5)
assert len(dos.regrid(grid).simplify().grid) == 4
adaptive = delta.decompose_adaptive()
assert z.gf_distance(delta, adaptive, [.5j,1j]) < 1e-6
total = dos.integrate(lambda e: e*e)
assert abs(adaptive.spectrum.refine().moment(0)-total) < 2e-6
print("# integrated bath", bath.spectrum.moment(0).real)
print(pole.energy, pole.weight.real, variance-pole.weight.real)
