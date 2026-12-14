import numpy as np
from cmath import log
from math import pi

bands = np.loadtxt("input.dat")
with open("reference.dat", "w") as out:
    print("# omega  ReG  ImG  ReDelta  ImDelta  ImWeiss", file=out)
    for n in range(8):
        iw = 1j*(2*n+1)*pi/16
        q = iw+.25-.16/iw
        g = sum(y*(log(q-l)-log(q-r)) for l, r, y in bands)
        d = q+.5-1/g
        w = 1/(iw+.85-d)
        print(iw.imag, g.real, g.imag, d.real, d.imag, w.imag, file=out)
