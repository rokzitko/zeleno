import numpy as np
from statistics import NormalDist

e, p = np.loadtxt("input.dat").T
w = np.linspace(-2,2,1025)
def gaussian(x,b):
    return NormalDist(0,b/np.sqrt(2)).pdf(x)

a = [sum(m*gaussian(x-y,.08) for y,m in zip(e,p)) for x in w]
b = -(1/(w[:,None]-e+.08j) @ p).imag/np.pi
c = [sum(m*gaussian(np.log(x/y),.22)/abs(x) for y,m in zip(e,p) if x*y > 0) for x in w]
np.savetxt("reference.dat", np.c_[w,a,b,c], header="omega Gaussian Lorentz log", fmt="%.16g")
