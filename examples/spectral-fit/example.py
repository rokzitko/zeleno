import numpy as np
import zeleno as z

y, re, im, sd = np.loadtxt("input.dat").T
g = re+1j*im
basis = 1/(1j*y-np.array([-1.,0.,1.])[:,None])
fit = z.fit_spectral_weights(basis,g,errors=sd)
print("# weights:",fit.weights)
v = fit.weights@basis
for row in zip(y,v.real,v.imag,abs(v-g)/sd):
    print(*row)
