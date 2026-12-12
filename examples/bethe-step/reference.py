import numpy as np

x, a = np.loadtxt("input.dat").T
u, p = np.polynomial.legendre.leggauss(8)
e = x[:-1,None]+(1+u)/256
mass = np.interp(e,x,a)*p/256
rows = []
for w in (2*np.arange(64)+1)*np.pi/32:
    y = w+.16/w
    g = 2*(y-np.sqrt(y*y+1))
    sampled = y-mass.sum()/(mass*y/(y*y+e*e)).sum()
    rows.append([w,g,g/4,-1/(w-g/4),sampled-g/4])
np.savetxt("reference.dat",rows,header="omega ImG ImDelta ImWeiss ImError",fmt="%.16g")
