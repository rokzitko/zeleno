import numpy as np
import zeleno as z

p = np.array([[1., -1j], [1j, 1.]])/2
q = np.eye(2)-p
zero = np.zeros_like(p)
fermion = z.MatrixSpectrum([-1., 1.], [p/4, p/4], [z.MatrixPole(0., q)])
c = [zero, zero, p/4]
np.testing.assert_allclose(fermion.continuum(0), p/4)
np.testing.assert_allclose(fermion.moment(0), p/2+q)
np.testing.assert_allclose(fermion.moment_about(2, 0.), p/6)
np.testing.assert_allclose(fermion(1j), -1j*(np.pi*p/8+q))
full = z.matrix_completed_transform(fermion, 1j, c)
np.testing.assert_allclose(full.value, -1j*(p/2+q))

boson = z.MatrixSpectrum([-1., 0., 1.], [-p, zero, p])
d = [zero, zero, zero, p]
for beta in np.loadtxt("input.dat"):
    compact = fermion.occupation(1/beta)
    n = z.matrix_completed_occupation(fermion, 1/beta, c)
    np.testing.assert_allclose(fermion.imaginary_time(beta, beta), -compact)
    gt = z.matrix_completed_imaginary_time(fermion, beta, beta, c)
    np.testing.assert_allclose(gt, -n, atol=1e-13)
    mid = boson.boson_time(beta/2, beta)
    total = z.matrix_completed_boson_time(boson, beta/2, beta, d)
    off = z.completed_boson_time(boson.element(0, 1), beta/2, beta,
                                 [0., 0., 0., p[0,1]])
    np.testing.assert_allclose(total[0,1], off)
    print(beta, compact[0,1].imag, n[0,1].imag, n[0,0].real,
          np.trace(mid).real, np.trace(total).real)
