"""Compare paired propagation with literal deletion and independent estimators."""
import numpy as np
import pytest
import zeleno as z


def test_delete_before_rounding_and_center_before_squaring():
    x = np.array([1e16, 1., 2., 3.])
    assert z.jackknife_mean(x).replicas[0] == 2.
    assert z.jackknife_mean(x+1j*x[::-1]).replicas[3].imag == 2.
    assert z.jackknife(lambda q: .1, np.arange(10)).error == 0.
    assert z.jackknife_mean([-1e200, 1e200]).error == pytest.approx(1e200)
    with pytest.raises(ValueError):
        z.propagate(np.add, z.jackknife_mean(x), z.jackknife_mean(x[1:]))
    with pytest.raises(ValueError):
        z.propagate_dyson(np.ones(2), z.jackknife_mean(x))
    # One replica is singular though the full estimate is regular.
    with pytest.raises(ValueError):
        z.propagate_dyson(1., z.jackknife_mean([0.,1.]))


def test_dyson_and_fixed_window_fit_delete_entire_traces():
    w = np.arange(-3,4)/8
    g0 = 1/(w+.25j)
    scale = np.array([.6,.9,1.1,1.4])
    g = 1/(w+.25j - scale[:,None]*(-2*w-1j*(.01+w*w)))
    sigma = z.propagate_dyson(g0,z.jackknife_mean(g),inverse=True)
    result = z.propagate_low_energy(w,sigma,.375,z.SlopeFit.cubic)
    def reference(data):
        s = 1/g0-1/data.mean(axis=0)
        return [1/(1-np.polyfit(w,s.real,3)[2]), np.polyfit(w*w,-s.imag,1)[1]]
    expected = np.array([reference(np.delete(g,j,0)) for j in range(len(g))])
    np.testing.assert_allclose(result.value,reference(g),rtol=0,atol=6e-16)
    np.testing.assert_allclose(result.replicas,expected,rtol=0,atol=6e-16)
    np.testing.assert_allclose(result.covariance(),3*np.cov(expected.T,bias=True),atol=5e-17,rtol=0)
    np.testing.assert_allclose(result.error,np.sqrt(3*expected.var(axis=0)),rtol=2e-13)
    np.testing.assert_allclose(z.propagate_dyson(g0,sigma).value,g.mean(axis=0),rtol=5e-16)


@pytest.mark.skipif(not hasattr(z,"matrix_dyson"),reason="requires Eigen")
def test_noncommuting_matrix_dyson_with_correlated_inputs():
    h = np.array([[.3,.25j],[-.25j,-.2]])
    u = np.array([[1.,.2],[.2,.5]])
    a = np.array([.1,.2,.3,.4])[:,None,None,None]
    g0 = np.linalg.inv(1j*np.array([.2,.6])[:,None,None]*np.eye(2)-h+a*np.eye(2))
    sigma = (a-.3j)*u*np.ones((2,1,1))
    x, y = z.jackknife_mean(g0), z.jackknife_mean(sigma)
    g = z.propagate_dyson(x,y,matrix=True)
    ref = []
    for j in range(4):
        inv = np.linalg.inv(np.delete(g0,j,0).mean(axis=0))
        ref.append(np.linalg.inv(inv-np.delete(sigma,j,0).mean(axis=0)))
    np.testing.assert_allclose(g.replicas,ref,rtol=2e-15,atol=2e-16)
    inferred = z.propagate_dyson(x,g,matrix=True,inverse=True)
    np.testing.assert_allclose(inferred.replicas,y.replicas,rtol=0,atol=6e-16)
    difference = z.propagate(np.subtract,inferred,y)
    assert difference.error.max() < 1e-15
    with pytest.raises(ValueError):
        z.propagate_dyson(x,y)


def test_transform_with_paired_exterior_and_resolution_shifts():
    w = np.array([.5j,1j,3j])
    a = np.array([.1,.3,.2,.4])
    bins = z.jackknife_mean(a[:,None]*np.ones(3))
    interior = z.propagate_transform([-1.,0.,1.],bins,w)
    full = z.propagate_transform([-1.,0.,1.],bins,w,coefficients=z.jackknife_mean(a[:,None]))
    # Constant density with symmetric cutoff: the entire transform is -i*pi*A.
    np.testing.assert_allclose(full.value,-1j*np.pi*a.mean(),atol=2e-16,rtol=0)
    np.testing.assert_allclose(full.error,np.pi*a.std(ddof=1)/2,rtol=1e-15)
    change = z.resolution_scan(full,compact=interior,duplicate=full)
    tail = 2*np.arctan(w.imag)
    np.testing.assert_allclose(change["compact"].shift,1j*tail*a.mean(),atol=3e-16,rtol=0)
    np.testing.assert_allclose(change["compact"].error,tail*a.std(ddof=1)/2,rtol=2e-15)
    assert change["compact"].index == (2,)
    np.testing.assert_array_equal(change["duplicate"].error,0.)
    assert z.resolution_scan(1.,other=2.).get("other").error is None
    for bad in ([1.,2.], [1.,2.,np.inf]):
        with pytest.raises(ValueError):
            z.resolution_scan(w,bad=bad)


def test_binning_conserves_complex_moments_and_resolves_smooth_observables():
    poles = [z.Pole(-1.,.1j),z.Pole(.25,1.-.1j),z.Pole(1.,.5)]
    raw = z.Spectrum(poles=poles)
    binned = z.Spectrum(poles=z.bin_poles(poles,[-1.,0.,1.]))
    for n in (0,1):
        assert binned.moment(n) == pytest.approx(raw.moment(n),abs=2e-16)
    assert binned.moment(2)-raw.moment(2) == pytest.approx(.25*.75*(1.-.1j))
    assert z.bin_poles([],[-1.,1.]) == []
    with pytest.raises(ValueError):
        z.bin_poles(poles,[-.5,1.])
    with pytest.raises(ValueError):
        z.bin_poles(poles,[1.,1.])
