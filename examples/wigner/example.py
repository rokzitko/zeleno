import numpy as np
import zeleno as z

for u, center, w, shorter, steps in np.loadtxt("input.dat", ndmin=2):
    t = np.linspace(0, 2*center, int(steps)+1)
    x, y = t[:, None], t[None, :]
    lesser = 1j*np.cos(x)*np.cos(y)
    greater = -1j*np.exp(-1j*u*(x-y))*np.sin(x)*np.sin(y)
    data = z.Keldysh(t, lesser, greater)
    trace = data.wigner_trace(z.Component.retarded, center)
    r = trace.transform(w)
    drift, spacing = z.diagnose_window(trace, [w], shorter, atol=.01)
    print(int(steps), r.real, r.imag, drift.value)
