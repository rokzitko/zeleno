import numpy as np

e, gamma = np.loadtxt("input.dat")
w = np.linspace(-2,2,513)
d = (w-e)**2+gamma**2
np.savetxt("reference.dat", np.c_[w,gamma/(np.pi*d),(w-e)/d,-gamma/d],
           header="omega A ReG ImG", fmt="%.16g")
