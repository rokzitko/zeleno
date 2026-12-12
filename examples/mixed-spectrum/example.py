import numpy as np
from zeleno import Pole, Spectrum, diagnose_fermion, report_dict

energy, density = np.loadtxt("input.dat").T
s = Spectrum(energy, density, [Pole(-3, 0.2), Pole(3, 0.3)])
print(s.moment(0).real, s.moment(1).real, s.occupation(0).real)
checks = diagnose_fermion(s, first_moment=.3, temperature=0., measured_occupation=.45)
for row in report_dict(checks)["findings"]:
    print("#", row["test"], row["status"])
print("# regular density at the lower pole:", s.continuum(-3).real)
