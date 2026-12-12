import mpmath as mp
import numpy as np

mp.mp.dps = 35
def n(t):
    if not t:
        return 1/3
    left = mp.quad(lambda x: (1+x)/(1+mp.exp(x/t)), [-1,0])
    right = mp.quad(lambda x: (1-x/2)/(1+mp.exp(x/t)), [0,2])
    return float(2*(left+right)/3)

np.savetxt("reference.dat", [[t,n(t),1,1/3] for t in np.arange(33)/64],
           header="T n M0 M1", fmt="%.16g")
