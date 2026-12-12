import numpy as np

w = np.arange(-512,513)/256
runs = np.zeros((4,len(w)))
n = 0
for j,e,m in np.loadtxt("input.dat"):
    n += m/4/(1+np.exp(e/.05))
    if e == 0:
        runs[int(j)] += m*np.exp(-(w/.02)**2)/(.02*np.sqrt(np.pi))
    else:
        use = w*e > 0
        x = abs(w[use])
        u = np.log(x/abs(e))-.25**2/4
        runs[int(j),use] += m*np.exp(-(u/.25)**2)/(.25*x*np.sqrt(np.pi))
a = runs.mean(axis=0)
t, p = np.polynomial.legendre.leggauss(10)
x = w[:-1,None]+(1+t)/512
smooth = (np.interp(x,w,a)/(1+np.exp(x/.05)) @ p).sum()/512
np.savetxt("reference.dat", np.c_[w,runs[0],a,0*w+n,0*w+smooth], fmt="%.16g",
           header="omega first average n_raw n_smooth")
