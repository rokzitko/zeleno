import numpy as np
import pytest
import zeleno as z


def test_joint_jackknife():
    a = np.array([3., 1., 4., 1., 5., 9.])
    out = z.jackknife(lambda x: x*(1+2j), a)
    var = np.var(a,ddof=1)/len(a)
    np.testing.assert_allclose(out.covariance(),var*np.array([[1.,2.],[2.,4.]]))
    assert out.error == pytest.approx(np.sqrt(5*var))
    assert z.jackknife(lambda x,y: y/x,a,2*a).error == 0.
    with pytest.raises(ValueError):
        z.jackknife(lambda x: x,[1.])


def test_fit_stability_and_resolution():
    w = np.linspace(-1.,1.,21)
    sigma = 0.3-3*w-1j*(1e-6+w*w)
    a = z.low_energy(w,sigma,0.5)
    assert a.z == pytest.approx(0.25)
    assert a.damping == pytest.approx(1e-6,abs=1e-15)
    assert a.rms_residual < 1e-15
    r = z.diagnose_low_energy(w,sigma+w**3,0.5,1.,1e-2,1e-4)
    assert all(f.status == z.Status.inconclusive for f in r)
    with pytest.raises(ValueError):
        z.low_energy(w,sigma,0.01)


def test_crossings_and_resolution():
    s = z.suppression([-2.,-.3,0.,.5,1.],[1.,0.,0.,0.,.5],.1)
    assert s.suppressed
    assert s.left == pytest.approx(-.47)
    assert s.right == pytest.approx(.6)
    assert z.suppression([-1.,1.],[0.,0.],.01).right is None
    assert not z.suppression([-1.,1.],[0.,1.],.01).suppressed
    assert z.spectral_distance([-1.,1.],[1.,0.],[0.,1.]) == 1.
