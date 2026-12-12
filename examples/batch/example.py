import numpy as np
import zeleno as z

x = np.linspace(-1.,1.,257)
s = z.Spectrum(x,.75*(1-x*x),interpolation=z.Interpolation.steffen)
plan = z.TransformPlan(s)
w, eta = np.loadtxt("input.dat").T
freq = w+1j*eta
values = np.empty_like(freq)
plan.evaluate_into(freq, values, workers=2)
np.testing.assert_allclose(plan.evaluate(freq), values)
np.testing.assert_allclose(plan(1j), s(1j))
imaginary = z.Spectrum(x,-np.pi*np.real(s.density),interpolation=s.interpolation)
kk = z.TransformPlan(imaginary).kk(w[eta == 0])
np.testing.assert_allclose(kk, values[eta == 0].real, atol=1e-14)
for zeta, g in zip(freq,values):
    print(zeta.real, zeta.imag, g.real, g.imag)
