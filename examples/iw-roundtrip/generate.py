import numpy as np

w = np.pi*(2*np.arange(64)+1)/8
g = 1/(1j*w-.5)
np.savetxt("input.dat", np.c_[w,g.real,g.imag], header="omega ReG ImG", fmt="%.17g")
