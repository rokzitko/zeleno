import mpmath as mp
import numpy as np

mp.mp.dps = 60
data = []
for u, eta in np.loadtxt("input.dat"):
    a = mp.mpf(u)/2
    # q=i x. The physical root has x>0.
    x, = [v for v in mp.polyroots([1,-eta,a*a-.25,-eta*a*a])
          if not v.imag and v.real > 0]
    y = x/(x*x+a*a)
    data.append([u,eta,y,eta*a*a/x,y/4])
np.savetxt("reference.dat",np.array(data,float),header="U eta -ImG -eta_ImSigma -ImDelta")
