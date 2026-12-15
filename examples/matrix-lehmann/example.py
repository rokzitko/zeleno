import numpy as np
import zeleno as z

d, f = np.zeros((2,4,4))
d[0,1] = d[2,3] = f[0,2] = 1
f[1,3] = -1
ops = [(d+f)/np.sqrt(2), 1j*(d-f)/np.sqrt(2)]
for a, b, beta in np.loadtxt("input.dat"):
    s = z.matrix_lehmann([0,a,b,a+b], ops, beta).spectrum
    n = s.integrate(lambda e: z.fermi(e, 1/beta))
    inv = z.MatrixGF(s).inverse().decompose_adaptive()
    np.testing.assert_allclose(inv.constant, -s.moment(1), atol=1e-14)
    print(beta, -inv.constant[0,1].imag, n[0,0].real, n[0,1].imag)
