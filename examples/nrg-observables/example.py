import sys
import numpy as np
import zeleno as z

runs = [[] for _ in range(4)]
for j,e,m in np.loadtxt("input.dat"):
    runs[int(j)].append(z.Pole(e,m))
p = z.z_average(runs)
raw = z.Spectrum.from_poles(p)
if any(f.status != z.Status.passed for f in z.diagnose_fermion(raw)):
    raise ValueError("Check twist weights")
w = np.arange(-512,513)/256
first, avg = [z.nrg_broaden(lines,w,.25,.02,z.Crossover.peak) for lines in (runs[0],p)]
s = z.Spectrum(w,avg)
print("# broadened mass", s.moment(0).real)
np.savetxt(sys.stdout, np.column_stack([w, first.real, avg.real,
           np.full(w.size,raw.occupation(.05).real), np.full(w.size,s.occupation(.05).real)]))
