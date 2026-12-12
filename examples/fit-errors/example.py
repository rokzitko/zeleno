import numpy as np
import zeleno as z

w = np.arange(-3, 4)/8
a = np.loadtxt("input.dat")[:, None]
g0 = 1/(w+.25j)
bins = 1/(w+.25j - a*(-2*w-1j*(.01+w*w)))
sigma = z.propagate_dyson(g0, z.jackknife_mean(bins), inverse=True)
fit = z.propagate_low_energy(w, sigma, .375)
print(*fit.value, *fit.error, fit.covariance()[0, 1])
