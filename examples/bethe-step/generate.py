import numpy as np

e = np.linspace(-1,1,257)
np.savetxt("input.dat", np.c_[e,2*np.sqrt(1-e*e)/np.pi], header="E DOS", fmt="%.17g")
