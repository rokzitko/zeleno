import numpy as np

w,r,i = np.loadtxt("input.dat").T
rows = []
for width in np.arange(1,17)/64:
    use = abs(w) <= width
    x = w[use]
    def fit(a,y):
        coeff = np.linalg.lstsq(a,y,rcond=None)[0]
        return coeff,y-a@coeff
    l,_ = fit(np.vander(x,2),r[use])
    c,dr = fit(np.vander(x,4),r[use])
    d,di = fit(np.vander(x*x,2),-i[use])
    rows.append([width,1/(1-l[0]),1/(1-c[2]),d[1],np.sqrt(np.mean(dr**2+di**2))])
np.savetxt("reference.dat",rows,header="width Z_linear Z_cubic damping rms",fmt="%.16g")
