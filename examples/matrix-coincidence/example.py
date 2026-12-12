import numpy as np
import zeleno as z

for j, v in np.loadtxt("input.dat"):
    h = np.array([[0, 1j*j, v], [-1j*j, 0, 0], [v, 0, 0]])
    energies, states = np.linalg.eigh(h)
    lines = [z.MatrixPole(e, np.outer(u, u.conj()))
             for e, u in zip(energies, states[:2].T)]
    local = z.MatrixSpectrum(poles=lines)
    pole, = z.matrix_bath_poles(local)
    print(j, v, lines[1].weight[1,1].real, j*j+v*v,
          pole.energy, pole.weight[0,0].real)
