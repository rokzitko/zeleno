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
ratio = z.scan_self_energy(w, f/g)
print("# worst ratio frequency", ratio.frequency)
sym = z.improved_self_energy(1., g[2], f[2], f[2], 2*f[2])
sp = z.spectral_self_energy(w, 1., g, f, 2*f, crossover=(.5, 2.), endpoint=z.KKEndpoint.subtracted)
print("# damping at zero: symmetric, spectral", -sym.imag, -sp.raw[2].imag)
