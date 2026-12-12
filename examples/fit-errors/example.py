import numpy as np
import zeleno as z

w = np.arange(-3, 4)/8
a = np.loadtxt("input.dat")[:, None]
g0 = 1/(w+.25j)
bins = 1/(w+.25j - a*(-2*w-1j*(.01+w*w)))
sigma = z.propagate_dyson(g0, z.jackknife_mean(bins), inverse=True)
fit = z.propagate_low_energy(w, sigma, .375)
print(*fit.value, *fit.error, fit.covariance()[0, 1])
width = z.propagate(lambda pair: pair[0]*pair[1], fit)
print("# interaction half-width and error:", width.value, width.error)
total = z.propagate(lambda pair: pair[0]*(.25+pair[1]), fit)
print("# total half-width and error:", total.value, total.error)
before = z.low_energy(w, (1/g0-1/bins).mean(axis=0), .375)
print("# invert before averaging:", before.z, before.damping)
