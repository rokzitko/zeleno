import numpy as np
import zeleno as z

d = np.zeros((4,4))
d[0,1] = d[2,3] = 1
for u, beta in np.loadtxt("input.dat"):
    s = z.lehmann([0,-u/2,-u/2,0], d, beta).spectrum
    g = z.GF(s)
    sigma = u/2 + (u*u/4)/z.GF.frequency()
    n = z.matsubara_sum(g, beta)
    double = z.matsubara_sum_product(g, sigma, beta)/u
    expected = .5/(1+np.exp(beta*u/2))
    audit = z.audit_impurity(g,sigma,z.GF(0.),u,-u/2,beta,.5,expected,
                             particle_hole=True,imposed=["Half filling"])
    assert all(f.status != z.Status.failed for f in audit)
    occ, empty = s.thermal_split(1/beta)
    pairs = z.convolve(occ.reflected(), empty)
    energy = s.reweight(lambda e: e+u/2)
    np.testing.assert_allclose(energy.occupation(1/beta), u*double, atol=1e-14)
    print(beta, n.real, double.real, z.bubble(g, g, beta).real,
          pairs.pole_weight(u/2, 2*u).real)
