import numpy as np
import zeleno as z

e, a, b, c, d = np.loadtxt("input.dat").T
v = np.array([a+1j*b, c+1j*d])
h = np.array([[-.31, .1+.17j], [.1-.17j, .4]])
system = np.block([[h, v], [v.conj().T, np.diag(e)]])
energies, states = np.linalg.eigh(system)
lines = [z.MatrixPole(x, np.outer(u, u.conj()))
         for x, u in zip(energies, states[:2].T)]
local = z.MatrixSpectrum(poles=lines)
inverse = z.matrix_bath_poles(local)
for pole in inverse:
    r = pole.weight
    print(pole.energy, np.linalg.matrix_rank(r, tol=1e-12),
          r[0,0].real, r[0,1].imag, r[1,1].real)

# Alternative partition: the second input line represents a known self-energy.
sigma = z.MatrixPole(e[1], np.outer(v[:,1], v[:,1].conj()))
parts = z.separate_matrix_bath_poles(inverse, [sigma], energy_tolerance=1e-12)
remaining = parts[1].bath.weight
np.testing.assert_allclose(remaining, np.outer(v[:,2], v[:,2].conj()), atol=1e-13)
print("# remaining trace at 0.17:", np.trace(remaining).real)
