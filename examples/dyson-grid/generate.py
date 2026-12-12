import numpy as np

# Thin out a beta=pi mesh to span several decades.
n = 2.**np.arange(26)-1
w = 2*n+1
np.savetxt("input.dat", np.c_[w,-1/w,-w/(w*w+1)], fmt="%.17g",
           header="omega ImG0 ImG")
