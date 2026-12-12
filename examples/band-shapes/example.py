import numpy as np
import zeleno as z

for w in np.loadtxt("input.dat"):
    box = z.hilbert([-1., 1.], [.5, .5], 1j*w)
    print(w, -z.semicircle(1j*w).imag, -z.chain(1j*w).imag, -box.imag)
