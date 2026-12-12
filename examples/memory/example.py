import numpy as np
import zeleno as z


def retarded(data):
    n = len(data.times)
    columns = [[data(z.Component.retarded, i, j) for i in range(j, n)]
               for j in range(n)]
    return z.TwoTime(data.times, columns)


for end, cutoff, steps in np.loadtxt("input.dat"):
    n = int(steps)
    t = np.linspace(0, end, n+1)
    half = np.full((n+1, n+1), .5j)
    g = z.Contour(z.Keldysh(t, half, -half))
    sigma = g  # unit hopping to a second identical level
    kernel = z.langreth(g, sigma)
    r = z.volterra(retarded(g.real), retarded(kernel.real))
    full = z.contour_dyson(g, sigma)
    short = z.contour_dyson(g, z.truncate_memory(sigma, cutoff))
    drift = z.diagnose_memory(full, short, atol=.01)[0]
    np.testing.assert_allclose(r(n, 0), full.real(z.Component.retarded, n, 0))
    column = [r(i, 0) for i in range(n+1)]
    area = z.fourier(t, column, 0.)
    np.testing.assert_allclose(r.transform(0, 0.), area)
    np.testing.assert_allclose(r.wigner_trace(end/2).transform(0.), area)
    print(n, abs(r(n, 0)+1j*np.cos(end)), drift.value, -area.imag)
