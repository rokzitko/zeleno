import numpy as np
import zeleno as z

w = np.loadtxt("input.dat")
f = 1/(w-1+.1j)
g = .5/(w+1+.3j)+.5*f
r = z.compare_self_energy(w, 1., g, f, f, 2*f, floor=.01)
for scan in (r.ratio, r.symmetric):
    print(scan.violations, scan.clipped, scan.minimum_damping,
          min(-np.imag(scan.corrected)))
print("# maximum difference and frequency", r.max_difference, r.frequency)
