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
