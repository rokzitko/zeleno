"""Independent active-set enumeration and matrix covariance."""
import itertools
import numpy as np
import pytest
import zeleno as z


def test_weighted_projection_with_pole_and_irregular_continuum():
    x = np.array([-2.,-.3,.2,1.])
    raw = np.array([-.2,.8,.4,-.05,.35])
    sd = np.array([.3,.5,.4,.6,.7])
    s = z.Spectrum(x,raw[:-1],[z.Pole(1.5,raw[-1])])
    target = np.array([1.,.1,.55])
    # Integrate each linear basis function by independent Gauss quadrature.
    u, weights = np.polynomial.legendre.leggauss(3)
    m = np.zeros((3,5))
    for a,b in zip(x,x[1:]):
        v = (a+b)/2+u*(b-a)/2
        basis = np.array([np.interp(v,x,y) for y in np.eye(4)])
        m[:,:4] += (b-a)/2*(v**np.arange(3)[:,None]*weights)@basis.T
    m[:,-1] = 1.5**np.arange(3)
    feasible = []
    for active in itertools.product([False,True],repeat=5):
        j = np.array(active)
        if j.sum() < 3:
            continue
        a = m[:,j]*sd[j]
        y = np.zeros(5)
        y[j] = raw[j]+sd[j]*np.linalg.lstsq(a,target-m[:,j]@raw[j],rcond=None)[0]
        if y.min() >= 0 and np.linalg.norm(m@y-target) < 1e-12:
            feasible.append(y)
    best = min(feasible,key=lambda y:np.linalg.norm((y-raw)/sd))
    r = z.reconstruct_spectrum(s,target,sd,atol=1e-13)
    fit = r.spectrum
    np.testing.assert_allclose([*fit.density,fit.poles[0].weight],best,atol=2e-12,rtol=0)
    assert max(r.moment_errors) < 1e-12
    assert r.chi_square == pytest.approx(sum(((best-raw)/sd)**2),abs=5e-12)
    assert r.max_pull == pytest.approx(max(abs((best-raw)/sd)),abs=3e-12)
    assert -fit(.1).imag == pytest.approx(np.pi*fit.continuum(.1))
    np.testing.assert_array_equal(s.density,raw[:-1])


def test_impossible_constraints_and_no_silent_fallback():
    s = z.Spectrum(poles=[z.Pole(-1,-.5),z.Pole(1,.5)])
    for moments in ([-1.],[1.,2.],[],[1.,0.,1.]):
        with pytest.raises(ValueError):
            z.reconstruct_spectrum(s,moments)
    with pytest.raises(RuntimeError,match="converge"):
        z.reconstruct_spectrum(s,[1.],limit=1)
    with pytest.raises(ValueError):
        z.reconstruct_spectrum(s,[1.],[0.,.1])
    with pytest.raises(ValueError):
        z.reconstruct_spectrum(z.Spectrum([-1,0,1],[0,1,0],interpolation=z.Interpolation.steffen),[1])
    for scale in (1e-8,1e15):
        fit = z.reconstruct_spectrum(z.Spectrum([-1,0,1],[0,0,0]),[1.],[scale]*3)
        assert fit.spectrum.moment(0) == pytest.approx(1.,abs=1e-15)


def test_boundary_rounding_and_jointly_incompatible_targets():
    s = z.Spectrum(poles=[z.Pole(.3,.1),z.Pole(.8,0.)])
    assert z.reconstruct_spectrum(s,[.1,.03]).chi_square == 0.
    s = z.Spectrum(poles=[z.Pole(e,0.) for e in (-1.,0.,1.)])
    # Each separate bound passes, but <E^2> >= |<E>| on this support.
    with pytest.raises(ValueError,match="joint"):
        z.reconstruct_spectrum(s,[1.,.8,.2])


def test_normalization_after_clipping_the_least_precise_line():
    s = z.Spectrum(poles=[z.Pole(-1.,-.1),z.Pole(1.,1.3)])
    r = z.reconstruct_spectrum(s,[1.],[1.,.001])
    assert r.spectrum.poles[0].weight == 0.
    assert abs(r.spectrum.poles[1].weight-1.) < 1e-14
    assert r.max_pull == pytest.approx(300.)
    s = z.Spectrum(poles=[z.Pole(-1.,-.2),z.Pole(1.,-.1)])
    r = z.reconstruct_spectrum(s,[1.])
    np.testing.assert_allclose([p.weight for p in r.spectrum.poles],[.45,.55],atol=2e-15,rtol=0)


@pytest.mark.skipif(not hasattr(z,"MatrixSpectrum"),reason="requires Eigen")
def test_matrix_projection_nambu_and_basis_rotation():
    raw = np.array([[[.9,.25j],[-.25j,-.1]],[[.3,.1],[.1,.4]],[[.04,.02],[.02,.52]]])
    x = [-1.,0.,1.]
    unit = np.eye(2,dtype=complex)
    def repair(a, **kwargs):
        return z.reconstruct_matrix_spectrum(z.MatrixSpectrum(x,a),[unit],**kwargs)
    out = repair(raw)
    u = np.array([[1,1j],[1j,1]])/np.sqrt(2)
    rotated = repair(u@raw@u.conj().T)
    np.testing.assert_allclose(rotated.spectrum.density,u@out.spectrum.density@u.conj().T,atol=2e-14)
    r = repair(raw,nambu=True)
    s = r.spectrum
    np.testing.assert_allclose(s.moment(0),unit,atol=2e-11,rtol=0)
    swap = unit[::-1]
    for w in (-.71,0.,.43):
        assert np.linalg.eigvalsh(z.damping(s(w))).min() > -1e-14
        np.testing.assert_allclose(s(w),-swap@s(-w).conj()@swap,atol=1e-14,rtol=0)
    with pytest.raises(ValueError,match="parity"):
        z.reconstruct_matrix_spectrum(z.MatrixSpectrum(x,raw),[unit,unit],nambu=True)
    with pytest.raises(ValueError):
        repair(raw,errors=[1.,1.,2.],nambu=True)
