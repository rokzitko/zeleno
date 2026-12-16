import mpmath as mp
import numpy as np

mp.mp.dps = 50
data = []
for h, count in np.loadtxt("input.dat"):
    p = 1/(1+mp.quad(lambda x: 1/(x*x+h*h),[1,2]))
    w = [(2*j+1)*mp.pi/8 for j in range(int(count))]
    n = .5+mp.fsum(.2/(v*v+.25)-.6/(v*v+1) for v in w)/4
    n -= .4*4*mp.polygamma(1,count+.5)/mp.pi**2
    r = .7*4/(mp.pi**3*count**2)
    data.append([h,p-(1-p)*h*h,p,count,n-r,n+r])
np.savetxt("reference.dat",np.array(data,float),header="eta Z_min Z_max count n_min n_max")
