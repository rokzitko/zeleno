import numpy as np

rng = np.random.default_rng(4137)
w = np.arange(-64,65)/256
re = .1-2*w+8*w**3+2e-4*rng.normal(size=len(w))
im = -.001-w*w-2*w**4+1e-4*rng.normal(size=len(w))
np.savetxt("input.dat", np.c_[w,re,im], header="omega ReSigma ImSigma", fmt="%.17g")
