import numpy as np

w = np.arange(-128,129)/64
g0 = 1/(w+.125j)
np.savetxt("input.dat", np.c_[w,g0.real,g0.imag], fmt="%.17g",
           header="zeleno-v1 real fermion 0.125\nomega ReG0 ImG0")
