import numpy as np
import zeleno as z

rows = np.loadtxt("input.dat")
runs = [[z.Pole(e, w) for j, e, w in rows if j == i] for i in (1, 2)]
poles = z.z_average(runs)
omega = [-.2, -.05, 0., .05, .1, .2]
peak = z.nrg_broaden(poles, omega, .4, .1, z.Crossover.peak)
output = z.nrg_broaden(poles, omega, .4, .1, z.Crossover.output)
for x, p, q in zip(omega, peak, output):
    print(x, p.real, q.real)
