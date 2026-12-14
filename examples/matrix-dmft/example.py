import numpy as np
import zeleno as zl

h = np.array([[.25, .1], [.1, -.25]])
t = np.diag([.5, -.25])
p = np.diag([.25, 0.])
z = zl.MatrixGF.frequency(2)
Sigma = zl.MatrixGF(zl.MatrixSpectrum(poles=[zl.MatrixPole(0, p)]))
q = z-h-Sigma
G = ((q-t).inverse() + (q+t).inverse())/2
G0 = (G.inverse() + Sigma).inverse()
Delta = z-h-G0.inverse()
np.testing.assert_allclose(Delta.high_frequency(1)[2], t@t, atol=1e-14)
poles = G.decompose()
for w in np.loadtxt("input.dat"):
    iw = 1j*w
    d = Delta(iw)
    np.testing.assert_allclose(G(iw), poles(iw), atol=1e-13)
    print(w, G(iw)[0, 0].imag, d[0, 1].real, d[0, 1].imag, G0(iw)[0, 0].imag)
