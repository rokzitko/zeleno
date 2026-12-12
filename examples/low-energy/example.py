import numpy as np
from zeleno import diagnose_low_energy, format_report

w, re, im = np.loadtxt("input.dat").T
report = diagnose_low_energy(w, re+1j*im, inner=0.1, outer=0.2,
                             z_tolerance=0.01, resolution=1e-4)
for line in format_report(report).splitlines():
    print("#", line)
print(report[0].value, report[1].value)
