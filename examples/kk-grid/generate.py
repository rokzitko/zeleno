import numpy as np

w = np.arange(-256,257)/64
np.savetxt("input.dat", np.c_[w,-.5/((w-.25)**2+.25)], header="omega ImG", fmt="%.17g")
