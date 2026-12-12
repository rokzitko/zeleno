import numpy as np
from zeleno import damping, project_damping

rows = np.loadtxt("input.dat")
g = rows[:, ::2] + 1j*rows[:, 1::2]
p = project_damping(g)
print(p.minimum_eigenvalue, p.correction_norm, *np.linalg.eigvalsh(damping(p.value)))
