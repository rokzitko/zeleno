from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from zeleno import Quench, Transition, diagnose_quench, read_tdnrg

rows = np.loadtxt("input.dat")
q = Quench([Transition(*row) for row in rows])
g = q.at(np.pi/4)
print(g.moment(0).real, -g(0).imag/np.pi)
print("# equal-time retarded:", q.retarded(np.pi/4, np.pi/4))
print("# time-averaged A(0):", -q.time_average()(0).imag/np.pi)
for result in diagnose_quench(q, np.pi/4):
    print("#", result.test, result.status.name)

with TemporaryDirectory() as tmp:
    path = Path(tmp)/"tdnrg_spec_site1.bin"
    np.savetxt(path, [[x, abs(o), w, 0, w*np.sign(o), 0] for x, o, w in rows])
    np.testing.assert_allclose(read_tdnrg(path).at(np.pi/4)(0), g(0))
