import numpy as np
import zeleno as z

den = z.MatrixGF.frequency(2)-np.array([[0,1j],[-1j,0]])
g = den.inverse()
local = den.schur_complement([0]).inverse()
proj = g.project(np.array([[1.],[0.]]))
x = z.GF.frequency()
pair = (x-1).inverse()*(x+1).inverse()
d = x*pair
for omega in np.loadtxt("input.dat"):
    w, v = 1j*omega, 1j*np.nextafter(omega,np.inf)
    assert abs(local(w)[0,0]-proj(w)[0,0]) < 1e-14
    assert abs(g.derivative(w)[0,0]-d.divided_difference(w,v)) < 1e-14
    assert abs(g.divided_difference(w,v)[0,0]-d.derivative(w)) < 1e-14
    assert np.allclose(g.adjoint()(w),g(w))
    assert np.allclose(g.reflected()(w),-g.transpose()(w))
    assert abs(d.adjoint()(w)+d.reflected()(w)) < 1e-14
    print(omega,local(w)[0,0].imag,d.derivative(w).real,pair(w).real)
