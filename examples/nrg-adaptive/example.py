import numpy as np
import zeleno as z

runs = []
for twist, e, s, w, elastic in np.loadtxt("input.dat"):
    bins = [z.AdaptivePole(e, s, w)]
    runs.append(z.AdaptiveRun(twist, 2., .1, 1., "spectrum", False, bins, elastic))
    runs[-1].validate()

omega = [-.1, 0., .05, .1, .15]
first = z.adaptive_broaden(runs, omega, alpha=1.)
thermal = z.adaptive_convolve(runs, omega, 1., .03, z.Convolution.fermi_derivative)
print("# Elastic weight before convolution:", first.elastic.real)
for x, y, t in zip(omega, first.density, thermal):
    print(x, y.real, t.real)
