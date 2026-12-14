"""Analytic Green functions, tested against independent resolvents and tails."""
import numpy as np
import pytest

import zeleno as zl


def test_atom_from_dyson_and_inverse_lines():
    z = zl.GF.frequency()
    atom = (z - 1/z).inverse()
    # Diagonalizing the two-level hopping Hamiltonian gives unit splitting
    # and identical local weights. No width or real grid is involved.
    g = atom.decompose()
    assert g.is_spectral and not atom.is_spectral
    np.testing.assert_allclose([p.energy for p in g.spectrum.poles], [-1, 1], atol=2e-15)
    np.testing.assert_allclose([p.weight for p in g.spectrum.poles], [.5, .5], atol=2e-15)
    assert g.inverse()(1.) == 0.
    with pytest.raises(ValueError):
        g.inverse()(0.)
    with pytest.raises(ValueError, match="decompose"):
        _ = atom.spectrum
    sigma = (z - g.inverse()).decompose()
    pole, = sigma.spectrum.poles
    assert pole.energy == 0 and pole.weight == pytest.approx(1)
    assert sigma.constant == sigma.linear == 0.
    assert (z - g.inverse())(1e14j) == pytest.approx(-1e-14j, abs=1e-28)


def test_nonunit_mass_and_lazy_composition():
    z = zl.GF.frequency()
    g = zl.GF(zl.Spectrum.from_poles([zl.Pole(-1, 1.5), zl.Pole(1, .5)]))
    inv = g.inverse().decompose()
    assert inv.linear == .5 and inv.constant == .25
    p, = inv.spectrum.poles
    assert p.energy == .5 and p.weight == pytest.approx(-.375)
    w = np.array([-.7, .125j, -.9j, 1+.8j])
    np.testing.assert_allclose(inv(w), (w*w-1)/(2*w-1), atol=1e-15)
    q = z - .16/z
    local = g(q)
    u = w-.16/w
    np.testing.assert_allclose(local(w), (2*u-1)/(u*u-1), atol=3e-15)
    np.testing.assert_allclose(local.high_frequency(4), [0, 0, 2, -1, 2.32, -1.32])
    # A direct subtraction of the leading terms at this scale gives zero.
    bath = .5*q + .25 - local.inverse()
    assert (1e12j*bath(1e12j)).real == pytest.approx(.375, abs=2e-15)
    with pytest.raises(ValueError, match="composition"):
        local.decompose()


def test_continuum_density_and_gap_pole_are_separate():
    g = zl.GF(zl.Spectrum([-2, -1, 1, 2], [1, 0, 0, 1]))
    with pytest.raises(ValueError, match="grid"):
        g.inverse().decompose()
    with pytest.raises(ValueError, match="interior"):
        g.inverse().decompose([-2, 0, 2])
    d = g.inverse().decompose(np.linspace(-2, 2, 4097))
    assert d.spectrum.continuum_support() == [(-2., -1.), (1., 2.)]
    pole, = d.spectrum.poles
    assert pole.weight == pytest.approx(-1/(2*np.log(2)-1), abs=3e-15)
    assert d.spectrum.continuum(.5) == 0.
    # Linear interpolation of a logarithmically slow cutoff controls this
    # tolerance; the isolated line above is independent of the mesh.
    assert d.spectrum.moment(0) == pytest.approx(-17/6, abs=2e-5)
    assert d(.5j) == pytest.approx(1/g(.5j), abs=2e-5)


def test_scalar_samples_preserve_physical_mesh():
    z = zl.GF.frequency()
    g = (z + .25).inverse()
    w = [-2., -.5, .75]
    gr = g.to_real(w, eta=.125)
    np.testing.assert_allclose(gr.inverse().values, np.array(w)+.25+.125j)
    assert gr.inverse().eta == .125
    with pytest.raises(ValueError):
        gr - g.to_real(w)
    b = zl.Statistics.boson
    gi = g.to_iw(3, 5, b)
    inv = gi.inverse()
    assert inv.statistics == b and inv.beta == 5
    np.testing.assert_allclose(inv.values, .25+1j*gi.omega)
    np.testing.assert_allclose((gi + inv - gi).values, inv.values)
    with pytest.raises(ValueError, match="sample 3"):
        z.to_iw(3, 5, b).inverse()


def test_invalid_decompositions_do_not_restrict_evaluation():
    signed = zl.GF(zl.Spectrum.from_poles([zl.Pole(0, 1), zl.Pole(1, -1)]))
    assert signed.inverse()(2.) == -2
    with pytest.raises(ValueError):
        signed.inverse().decompose()
    with pytest.raises(ValueError):
        signed.inverse().high_frequency()
    shifted = zl.GF(constant=.25j, linear=1)
    assert shifted.inverse()(0.) == -4j
    with pytest.raises(ValueError, match="non-real"):
        shifted.inverse().decompose()
    with pytest.raises(ValueError):
        shifted(np.inf)
    # G has a zero where two soft bands meet. An output mesh omitting zero
    # must not silently turn the inverse singularity into a finite panel.
    g = zl.GF(zl.Spectrum([-1, 0, 1], [1, 0, 1]))
    with pytest.raises(ValueError):
        g.inverse().decompose([-1, -.5, .5, 1])


@pytest.mark.skipif(not zl.build_info["eigen"], reason="requires Eigen")
def test_orbital_mixing_vs_three_level_hamiltonian():
    h = np.array([[.25, .1j], [-.1j, -.25]])
    v = np.array([[.4], [.2j]])
    sys = np.block([[h, v], [v.conj().T, np.array([[.125]])]])
    z = zl.MatrixGF.frequency(2)
    bath = zl.MatrixGF(zl.MatrixSpectrum(poles=[zl.MatrixPole(.125, v@v.conj().T)]))
    g = (z-h-bath).inverse()
    w = np.array([-.4, .25j, 1-.2j])
    ref = np.linalg.inv(w[:, None, None]*np.eye(3)-sys)[:, :2, :2]
    np.testing.assert_allclose(g(w), ref, atol=2e-14)
    np.testing.assert_allclose(g.high_frequency(3)[2:], [np.eye(2), h, (sys@sys)[:2, :2]], atol=2e-15)
    poles = g.decompose()
    np.testing.assert_allclose(poles(w), ref, atol=2e-14)
    np.testing.assert_allclose((poles.inverse().decompose())(w), np.linalg.inv(ref), atol=3e-14)
    np.testing.assert_allclose((h-z)(.5j), h-.5j*np.eye(2))
    with pytest.raises(ValueError):
        z - np.eye(3)
    with pytest.raises(ValueError, match="singular"):
        z.inverse()(0.)


@pytest.mark.skipif(not zl.build_info["eigen"], reason="requires Eigen")
def test_matrix_continuum_has_signed_hermitian_jump():
    a = np.array([[.5, .1j], [-.1j, .5]])
    g = zl.MatrixGF(zl.MatrixSpectrum([-1, 1], [a, a]))
    d = g.inverse().decompose(np.linspace(-1, 1, 101))
    np.testing.assert_allclose(d.linear, np.linalg.inv(2*a), atol=5e-15)
    np.testing.assert_allclose(d.spectrum.continuum(0.), -np.linalg.inv(a)/np.pi**2, atol=2e-15)
    line = zl.MatrixGF(zl.MatrixSpectrum(poles=[zl.MatrixPole(.5, a)]))
    np.testing.assert_array_equal(line.inverse()(.5), np.zeros_like(a))
