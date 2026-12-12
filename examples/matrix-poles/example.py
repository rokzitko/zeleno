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
for pole in z.matrix_bath_poles(local):
    r = pole.weight
    print(pole.energy, np.linalg.matrix_rank(r, tol=1e-12),
          r[0,0].real, r[0,1].imag, r[1,1].real)
