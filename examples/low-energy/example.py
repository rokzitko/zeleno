import numpy as np
from zeleno import diagnose_low_energy, format_report, low_energy_secant, scan_low_energy

w, re, im = np.loadtxt("input.dat").T
report = diagnose_low_energy(w, re+1j*im, inner=0.1, outer=0.2,
                             z_tolerance=0.01, resolution=1e-4)
for line in format_report(report).splitlines():
    print("#", line)
print(report[0].value, report[1].value)
sigma = re+1j*im
scan = scan_low_energy(w, sigma, [.05, .1, .2], .01)
print("# selected half-width:", scan.selected.half_width)
off = w != 0
secant = low_energy_secant(w[off], sigma[off])
print("# no zero sample:", secant.z, secant.damping)
