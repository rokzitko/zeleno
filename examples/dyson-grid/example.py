import sys
import numpy as np
import zeleno as z

w, a, b = np.loadtxt("input.dat").T
g0, g = 1j*a, 1j*b
sigma = z.self_energy(g0,g)
print("#", z.format_report(z.diagnose_cancellation(w,sigma,1e8)).replace("\n"," "))
np.testing.assert_allclose(z.dyson(g0,sigma.value).value, g, rtol=1e-14)
digits = [z.attainable_digits(c) for c in sigma.cancellation]
np.savetxt(sys.stdout, np.c_[w,sigma.value.imag,np.log10(sigma.cancellation),
                              1+w*sigma.value.imag,digits])
