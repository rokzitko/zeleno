import numpy as np
import zeleno as z

d,b,level,v2,n = np.loadtxt("input.dat")
x = np.linspace(d,b,int(n)+1)
unit = np.eye(2)
def lead(sign):
    y = [v2*(e*unit-sign*d*unit[::-1])/(np.pi*np.sqrt((e+d)*(e+b))) for e in x]
    return z.MatrixSpectrum.from_bands([z.MatrixBand(x,y,-.5,-.5)])

bath = lead(1) + lead(-1).reflected()
h = np.diag([level,-level])
states = z.matrix_bound_states(h,bath,-d,d)
for p in states:
    print(p.energy, p.weight[0,0].real, p.weight[0,1].real)
