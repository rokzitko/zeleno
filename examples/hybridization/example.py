import numpy as np
import zeleno as z

dos = z.Spectrum.from_poles([z.Pole(e, p) for e, p in np.loadtxt("input.dat")])
omega = [1., 10., 1e12]
direct = []
for w in omega:
    d = z.lattice_hybridization(dos, 1j*w).value
    print(w, w*w*d.real, -w*d.imag)
    direct.append(z.hybridization(1j*w+.5, dos(1j*w)))
worst = z.diagnose_cancellation(omega, direct, max_cancellation=1e8)[0]
print("# Sampled bath:", worst.status.name, "at", worst.frequency, worst.note)
