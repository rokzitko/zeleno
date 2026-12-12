import numpy as np
import zeleno as z

w = np.loadtxt("input.dat")
t = .25
bare = 1/(w+.5j)
g = np.array([z.dyson(g0, -.5j).value for g0 in bare])
sigma = [z.self_energy(g0, v).value for g0, v in zip(bare, g)]
np.testing.assert_allclose(sigma, -.5j)
d = 2j*g.imag
for bias in [0., .25, .5]:
    f = np.array([z.fermi(x-bias, t) for x in w])
    lesser, greater = -f*d, (1-f)*d
    report = z.diagnose_fdt(w, g, lesser, greater, t)
    print(bias, *(r.value for r in report))
