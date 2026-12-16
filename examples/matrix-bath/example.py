import numpy as np
import zeleno as z

h = np.array([[.25, .25+.5j], [.25-.5j, -.25]])
t = np.array([[0., .5j], [-.5j, .75]])
omega = np.loadtxt("input.dat", ndmin=1)
direct = []
for w in omega:
    a = 1j*w*np.eye(2)-h
    plus, minus = np.linalg.inv(a-t), np.linalg.inv(a+t)
    g, odd = (plus+minus)/2, (plus-minus)/2
    d = z.matrix_lattice_hybridization(g, t@odd, odd@t, t@g@t).value
    print(w, w*d[0,1].real, w*d[0,1].imag, -w*np.trace(d).imag)
    direct.append(z.matrix_hybridization(a, g))
report = z.diagnose_conditioning(omega, direct, 1e-8, 1e-13, 1e6)
for finding in report:
    print("#", finding.test, finding.status.name, "at", finding.frequency, finding.note)
