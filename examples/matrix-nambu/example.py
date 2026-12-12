import numpy as np
import zeleno as z

xi, gap, noise = np.loadtxt("input.dat")
e = np.hypot(xi,gap)
u = np.eye(2)
d = gap*np.array([[0,1],[-1,0]])
h = np.block([[xi*u,d],[d.T,-xi*u]])
unit = np.eye(4,dtype=complex)
p = (unit+h/e)/2
raw = z.MatrixSpectrum(poles=[z.MatrixPole(-e,unit-p-noise*p),
                              z.MatrixPole(e,1.04*p)])
r = z.reconstruct_matrix_spectrum(raw, [unit], nambu=True, atol=1e-14)
for pole in r.spectrum.poles:
    w = pole.weight.real
    print(pole.energy, w[0,0], w[2,2], w[0,3])
rotated = z.nambu_rotate(r.spectrum.poles[1].weight, np.pi/2)
print("# rotated anomalous weight:", rotated[0,3])
np.testing.assert_allclose(rotated[0,3], -.5j*gap/e)
