import numpy as np
import pytest
import zeleno as z


def test_positive_only_is_not_a_full_mesh():
    iw = np.array(z.matsubara_grid(64, 8))
    np.testing.assert_allclose(iw, 1j*np.pi*(2*np.arange(64)+1)/8)
    reflect = z.MatsubaraLayout.positive_conjugate
    with pytest.raises(ValueError, match="coordinate"):
        z.matsubara_values(iw.imag, 1/iw, 8)
    g = z.matsubara_values(iw.imag, 1/iw, 8, layout=reflect)
    assert z.iw_to_tau(g, 8, 4, m0=1) == pytest.approx(-.5)
    full = np.asarray(z.matsubara_grid(64, 8, full=True))
    np.testing.assert_allclose(g, 1/full)
    mixed = (1+.5j)/(full-.3)
    np.testing.assert_array_equal(z.matsubara_values(full.imag, mixed, 8), mixed)
    for bad in (iw.imag[::-1], iw.imag*2, iw.imag[1:]):
        with pytest.raises(ValueError):
            z.matsubara_values(bad, 1/iw, 8, layout=reflect)


def test_boson_zero_appears_once():
    b = z.Statistics.boson
    layout = z.MatsubaraLayout.positive_conjugate
    np.testing.assert_allclose(z.matsubara_grid(1, 2, b, True), [-1j*np.pi, 0, 1j*np.pi])
    assert list(z.matsubara_values([0, np.pi], [-3, 1j], 2, b, layout)) == [-1j, -3, 1j]
    with pytest.raises(ValueError):
        z.matsubara_values([0], [1j], 2, b, layout)
    with pytest.raises(ValueError):
        z.matsubara_grid(0, 2)


def test_arrays_preserve_shapes_conventions_and_cancellation():
    iw = z.matsubara_grid(32, 8, full=True)
    assert iw.shape == (64,) and iw.dtype == complex
    atom = z.Spectrum(poles=[z.Pole(-1,.5), z.Pole(1,.5)])
    g = atom(iw)
    for q in (iw[::3], iw[::-1], iw[:1], iw[:0]):
        assert atom(q).shape == q.shape
        np.testing.assert_allclose(atom(q), q/(q*q-1))
    sigma = z.self_energy(1/iw, g)
    np.testing.assert_allclose(sigma.value, 1/iw, rtol=2e-13)
    np.testing.assert_allclose(sigma.cancellation, 2*abs(iw)**2+1)
    np.testing.assert_allclose(z.dyson(1/iw, sigma.value).value, g)
    assert z.diagnose_cancellation(iw.imag, sigma, 10)[0].status == z.Status.inconclusive
    with pytest.raises(ValueError):
        z.self_energy(g, g[1:])
    with pytest.raises(ValueError):
        z.dyson([1,1], [0,1])
    tau = np.linspace(0, 8, 513)
    gt = atom.imaginary_time(tau, 8)
    np.testing.assert_allclose(gt, -.5*np.cosh(tau-4)/np.cosh(4))
    np.testing.assert_allclose(z.tau_to_iw(tau, gt, [-1,0]), g[31:33], atol=8e-6)
    mid = [0.,4.,8.]
    # Midpoint residual after M0 subtraction decays as N^-3 for this atom.
    full = z.matsubara_grid(64, 8, full=True)
    samples = full/(full**2-1)
    for v in (z.iw_to_tau(samples, 8, mid, 1), z.iw_to_tau_moments(samples, 8, mid, [1,0])):
        np.testing.assert_allclose(v, gt[::256], atol=3e-6)
