import numpy as np
import zeleno as z

for d, lam, n in np.loadtxt("input.dat"):
    bath = z.Spectrum([-d,d], [.5/d]*2)
    edges = z.logarithmic_grid(d, lam, int(n))
    star = z.discretize(bath, edges)
    chain = z.to_chain(star)
    short = chain.truncated(2)
    gauss = z.gauss_quadrature(bath, 2)
    assert z.moment_distance(bath, gauss, 4) < 1e-14
    coarse = star.compress_poles(d/2)
    assert z.moment_distance(star, coarse, 2) < 1e-14
    assert abs(chain.spectrum()(1j)-star(1j)) < 1e-14
    print(int(n), z.wasserstein_distance(star, bath),
          chain(1j).imag, short(1j).imag, gauss(1j).imag)
