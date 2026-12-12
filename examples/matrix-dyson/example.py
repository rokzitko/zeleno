import numpy as np
import zeleno as z

h = np.array([[.2, .3], [.3, -.2]])
v = np.array([[.4], [.3j]])
system = np.block([[h, v], [v.conj().T, np.zeros((1,1))]])
omega = np.loadtxt("input.dat")
off = []
solves = []
for w in omega:
    g0 = np.linalg.inv(1j*w*np.eye(2)-h)
    full = np.linalg.inv(1j*w*np.eye(3)-system)
    g = full[:2,:2]
    left = v@full[2:,:2]
    right = full[:2,2:]@v.conj().T
    c = v@full[2:,2:]@v.conj().T
    estimate = z.matrix_improved_self_energy(np.zeros_like(g), g, left, right, c)
    sigma = z.matrix_self_energy(g0, g).value
    np.testing.assert_allclose(estimate.value, sigma, atol=1e-13)
    solves.append(z.matrix_dyson(g0, sigma))
    np.testing.assert_allclose(solves[-1].value, g, atol=1e-13)
    off.append(estimate.value[0,1])
    print(w, g[0,0].real, g[0,0].imag, sigma[0,1].real)
for finding in z.diagnose_conditioning(omega, solves, 1e-8, 1e-13):
    assert finding.status == z.Status.passed, finding.note
tail = z.fit_tail(1j*omega, off, count=1)
print("# off-diagonal pole weight:", tail.moments[0])
np.testing.assert_allclose(tail.moments[0], -.12j)
