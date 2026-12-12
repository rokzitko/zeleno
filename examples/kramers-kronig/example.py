import numpy as np
from zeleno import kramers_kronig

energy, imaginary = np.loadtxt("input.dat").T
print(kramers_kronig(energy, imaginary, [0.0])[0])
