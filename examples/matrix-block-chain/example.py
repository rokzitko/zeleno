import numpy as np
import zeleno as z

a = np.array([[1,1j],[-1j,1]])
b = np.ones((2,2))
s = z.MatrixSpectrum([-1,1],[a,b],[z.MatrixPole(2,a)])
d = z.matrix_discretize(s,[-1,1])
star = z.matrix_star(d)
chain = z.matrix_to_chain(star)
short = chain.truncated(1)
assert chain.hopping[0].shape == (1,2)
points = 1j*np.loadtxt("input.dat")
values = [chain(w) for w in points]
assert z.matrix_check_causality(points,values).status == z.Status.passed
m = [s.moment(k) for k in range(3)]
report = z.matrix_check_moments(m,(-1,2))
report += z.matrix_check_samples(z.MatrixGF(d),points,values)
report += z.matrix_check_joint(points,values,[d.moment(k) for k in range(3)],atol=1e-12)
swap = np.eye(2)[::-1].copy()
assert z.matrix_check_symmetry(points.imag,values,swap).status == z.Status.failed
assert all(p.status == z.Status.passed for p in report)
for w in points:
    for r in (star(w),star.spectrum()(w),chain.spectrum()(w)):
        assert np.linalg.norm(r-d(w)) < 1e-12
    y = chain(w)[0,0]
    print(w.imag,y.real,y.imag,short(w)[0,0].imag)
