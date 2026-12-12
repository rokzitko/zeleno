import numpy as np

w = np.arange(-128,129)/64
g = .5/(w+.5+.125j)+.5/(w-.5+.125j)
np.savetxt("reference.dat",np.c_[w,-g.imag/np.pi,g.real,g.imag],
           header="omega A ReG ImG",fmt="%.16g")
