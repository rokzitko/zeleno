import numpy as np
import zeleno as z

w, a = np.loadtxt("input.dat").T
s = z.Spectrum(w, a)
for q in (-1., 0., 1., 1j):
    r = z.completed_transform(s, q, [0., 0., .25])
    print(q.real, q.imag, r.value.real, r.value.imag)
    if r.exterior is not None:
        print("# exterior:", r.exterior)
