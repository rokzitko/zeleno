import numpy as np

w = (2*np.arange(64)+1)*np.pi/16
g = (np.log(1j*w+1)-np.log(1j*w-2))/3
np.savetxt("reference.dat", np.c_[w,g.real,g.imag,-w*g.imag],
           header="omega ReG ImG Re_iwG", fmt="%.16g")
