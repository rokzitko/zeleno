import numpy as np
import zeleno as z

s = z.read_density("input.dat")
checks = z.diagnose_fermion(s, first_moment=1/3)
if any(f.status != z.Status.passed for f in checks):
    raise ValueError(z.format_report(checks))
for t in np.arange(33)/64:
    print(t, s.occupation(t).real, s.moment(0).real, s.moment(1).real)
