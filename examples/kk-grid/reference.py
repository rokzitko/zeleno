import numpy as np

def dispersion(x,y,w):
    # Integrate by parts; log singularities at knots are integrable.
    u = x-w
    log = np.log(np.where(u == 0,1,abs(u)))
    if w in (x[0],x[-1]):
        y = y-y[x == w]
    boundary = y[-1]*log[-1]-y[0]*log[0]
    panels = np.diff(y)/np.diff(x)*np.diff(u*(log-1))
    return (boundary-panels.sum())/np.pi

x, y = np.loadtxt("input.dat").T
w = x[abs(x) <= 1]
a = np.array([dispersion(w,y[abs(x) <= 1],v) for v in w])
b = np.array([dispersion(x,y,v) for v in w])
r = (w-.25)/((w-.25)**2+.25)
np.savetxt("reference.dat", np.c_[w,a,b,a-r,b-r], fmt="%.16g",
           header="omega short wide short_error wide_error")
