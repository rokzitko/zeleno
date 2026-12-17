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


def test_negative_weight():
    # Triangles of area 2 and 1/4 and a trapezoid of area 3 on unequal panels.
    x = [-3.,0.,1.,3.]
    y = [-2.,1.,-1.,-2.]
    assert z.negative_weight(x,y) == 5.25
    assert z.negative_weight([0.,1.,2.],[0.,-1.,0.]) == 1.
    assert z.negative_weight([0.,1.],[0.,2.]) == 0.
    # A tiny lobe would disappear in half the difference of two total masses.
    assert z.negative_weight([0.,1.],[-1e-12,1.]) == pytest.approx(5e-25/(1+1e-12),rel=2e-15,abs=0)
    assert z.negative_weight([0.,1e-308],[1e308,-1e308]) == pytest.approx(.25)
    assert z.negative_weight([0.,1e300],[-1e-100,1e250]) == pytest.approx(5e-151,rel=2e-15,abs=0)
    for grid,values in (([],[]),([1.,1.],y[:2]),(x,y[:-1]),([0.,1.],[1.,np.nan])):
        with pytest.raises(ValueError):
            z.negative_weight(grid,values)


def test_central_peak():
    # Ignore a larger satellite, include a plateau at half-height.
    x = [-5.,-3.,-2.,-1.,0.,.5,1.,2.]
    y = [8.,0.,1.,1.,2.,1.5,0.,6.]
    peak = z.central_peak(x,y)
    assert peak.height == 2.
    assert peak.left == -2.
    assert peak.right == pytest.approx(2/3)
    # Linear ramp through zero: A(0)=3, left crossing inside the same panel.
    p = z.central_peak([-3.,1.,2.],[0.,4.,3.],.75)
    assert (p.height,p.left,p.right) == (3.,-.75,None)
    assert z.central_peak([-1.,1.],[1.,1.]).left is None
    for level in (0.,1.,-1.,np.nan):
        with pytest.raises(ValueError):
            z.central_peak(x,y,level)
    for bad in ([1.,0.,1.],[1.,1.,-1.],[1.,np.inf,1.]):
        with pytest.raises(ValueError):
            z.central_peak([-1.,0.,1.],bad)


def test_cubic_and_interval_scan():
    # Distinct signed knots on a log-like mesh; separate a large static
    # term from the small slope signal. Compare to scaled SVD fits.
    x = np.array([-.8,-.4,-.17,-.05,-.001,.002,.07,.14,.3,.81])
    w = 1e-5*x
    s = .7+1e-5*(-2*x+.2*x*x+.7*x**3)-1j*(.01+.003*x**2)
    widths = 1e-5*np.array([.08,.18,.4,.82])
    for method,order in [(z.SlopeFit.linear,1),(z.SlopeFit.cubic,3)]:
        scan = z.scan_low_energy(w,s,widths,1e-8,method)
        assert [f.points for f in scan.fits] == [4,6,8,10]
        for fit,h in zip(scan.fits,widths):
            use = abs(w)<=h
            c = np.polynomial.polynomial.polyfit(w[use]/h,s[use].real-.7,order)
            assert abs(fit.z-1/(1-c[1]/h)) < 2e-14
            assert abs(fit.damping-.01) < 1e-15
        if order == 3:
            assert scan.selected.half_width == widths[-1]
            assert abs(scan.selected.z-1/3) < 1e-11
            assert scan.selected.rms_residual < 3e-16
        else:
            assert scan.selected is None
    with pytest.raises(ValueError):
        z.scan_low_energy(w,s,[1e-6,1.1e-6,2e-6],.1)
    with pytest.raises(ValueError):
        z.low_energy([-1,0,1],[0.,0.,0.],1,z.SlopeFit.cubic)
    with pytest.raises(ValueError,match="Singular"):
        z.low_energy([-1,-1e-20,1e-20,1],[0.]*4,1,z.SlopeFit.cubic)


def test_secant_and_damping_are_distinct_proxies():
    w = np.array([-.2,-.08,-.03,.04,.11,.23])
    s = .2-w+.07*w*w-1j*(.02+.3*w*w+.01*w)
    r = z.low_energy_secant(w,s)
    assert (r.lower,r.upper) == (-.03,.04)
    assert abs(r.z-1/(2-.07*.01)) < 1e-15
    assert abs(r.damping-.02036) < 1e-15
    assert z.low_energy_secant([-1,0,1],[-1j,-.2j,-1j]).damping == .2
    with pytest.raises(ValueError):
        z.low_energy_secant([1,2],[-1j,-1j])
