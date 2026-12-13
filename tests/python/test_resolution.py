"""Regression cases for extreme but representable scales."""
import warnings

import mpmath as mp
import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("kernel", [z.Convolution.gaussian, z.Convolution.fermi_derivative])
def test_nearly_elastic_line(kernel):
    # Unit mass in the logarithmic Gaussian coordinate, b = .02.
    for e in (1e-12, -1e-18, 1e-30):
        run = z.AdaptiveRun(.5,2.,1.,1.,"test",False,[z.AdaptivePole(e,.04,1.)])
        with mp.workdps(45):
            def f(t):
                u = 1-e*mp.exp(mp.mpf(".02")*t+mp.mpf(".0001"))
                k = (mp.exp(-u*u/2)/mp.sqrt(2*mp.pi) if kernel == z.Convolution.gaussian
                     else 1/(2+2*mp.cosh(u)))
                return k*mp.exp(-t*t)/mp.sqrt(mp.pi)
            ref = float(mp.quad(f,[-8,0,8]))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            v = z.adaptive_convolve([run],[1.],.5,1.,kernel,4)[0]
        # Piecewise-linear auxiliary grid, step .005/4 in log energy.
        assert abs(v/ref-1) < 3e-7
        assert len(caught) == int(abs(e) < 1e-13)
        if caught:
            assert caught[0].category is z.ZelenoNumericalWarning


@pytest.mark.parametrize("steps", [1,3,100001])
def test_displaced_panel(steps):
    h = steps*2.**-53
    s = z.Spectrum([-1.,-1.+h],[0.,2/h])
    assert s.moment(0) == 1
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assert s.occupation(0) == 1
        assert abs(s.occupation(.001)-1) < 1e-15
        assert abs(s.imaginary_time([0.,8.],8.).sum()+1) < 1e-15
        a,b = s.boson_time([0.,8.],8.)
        assert abs(a-b+1) < 1e-15
    assert len(caught) == (4 if steps < 64 else 0)
    if hasattr(z,"MatrixSpectrum") and steps == 3:
        m = np.array([[1.,.25j],[-.25j,1.]])
        ms = z.MatrixSpectrum(s.grid,[0*m,(2/h)*m])
        with pytest.warns(z.ZelenoNumericalWarning,match="Energy mesh") as caught:
            np.testing.assert_allclose(ms.occupation(.001),m,atol=1e-15,rtol=0)
        assert len(caught) == 1


def test_steffen_partial_occupation_and_thermal_jump():
    # With a horizontal tangent at the central maximum, the left panel is t+t²-t³.
    s = z.Spectrum([-1.,1.,3.],[0,1,0],[z.Pole(0,1j)],z.Interpolation.steffen)
    assert abs(s.occupation(0)-(2*(1/8+1/24-1/64)+.5j)) < 1e-15
    assert abs(s.imaginary_time([0.,32.],32.).sum()+s.moment(0)) < 2e-14


def test_gap_phase_and_residue():
    s = z.Spectrum([-1.5,-.5,.5,1.5],[1,0,0,1])
    residue = 1/(2*(np.log(3)-2/3))
    assert abs(z.bath_poles(s)[0].weight-residue) < 1e-15
    for q in (1e-18j,-1e-18j):
        with pytest.warns(z.ZelenoNumericalWarning,match="Hilbert") as caught:
            assert abs(q*z.lattice_hybridization(s,q).value-residue) < 3e-15
        assert len(caught) == 1
    p = z.Spectrum([0,1],[2,0])
    for op in (p,z.TransformPlan(p)):
        with pytest.warns(z.ZelenoNumericalWarning):
            assert abs(op(-.2+1e-18j).imag/1e-18-(2*np.log(6)-10)) < 3e-15
    half = np.linspace(.5,1.5,65)
    x = np.r_[-half[::-1],half]
    plan = z.TransformPlan(z.Spectrum(x,abs(x)-.5))
    with pytest.warns(z.ZelenoNumericalWarning):
        assert abs(plan(1e-18j)/1e-18j+1/residue) < 1e-15
    with warnings.catch_warnings():
        warnings.simplefilter("error",z.ZelenoNumericalWarning)
        assert abs(1e-10j*z.lattice_hybridization(s,1e-10j).value-residue) < 3e-15
        assert p(.25+1e-30j).imag < 0
        with pytest.raises(z.ZelenoNumericalWarning):
            z.TransformPlan(s).evaluate([1e-18j,2e-18j],workers=2)


def test_gap_warning_depends_on_actual_support():
    poles = [z.Pole(-1.,.5),z.Pole(1.,.5)]
    for s in (z.Spectrum.from_poles(poles),z.Spectrum([-.1,.1],[0.,0.],poles)):
        for op in (s,z.TransformPlan(s)):
            with pytest.warns(z.ZelenoNumericalWarning,match="Hilbert"):
                assert op(1e-18j) == -1e-18j
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # A discrete line in the continuum gap sets the nearest distance.
        s = z.Spectrum([-2.,-1.,1.,2.],[1,0,0,1],[z.Pole(0.,1.)])
        assert z.TransformPlan(s)(1e-18j) == s(1e-18j)


def test_cached_zero_mass_and_parallel_warnings():
    s = z.Spectrum([-1,1],[-1,1])
    q = 2.**56
    args = np.array([q,2j*q,1j,-q])
    for workers in (1,3):
        with pytest.warns(z.ZelenoNumericalWarning,match="3 affected.*index 1") as caught:
            g = z.TransformPlan(s).evaluate(args,workers)
        assert len(caught) == 1
        np.testing.assert_allclose((args*args*g)[[0,1,3]],2/3,rtol=2e-15)
    with warnings.catch_warnings():
        warnings.simplefilter("error",z.ZelenoNumericalWarning)
        assert z.TransformPlan(z.Spectrum([-1,1],[.5,.5]))(q)*q == 1.
        assert z.TransformPlan(s)(1j) == s(1j)


def test_dyson_formation():
    d = 2.**-28
    g0,sigma = 1+d-1j*d*d,1-d
    with mp.workdps(80):
        ref = complex(1/(1/mp.mpc(g0)-mp.mpc(sigma)))
    with pytest.warns(z.ZelenoNumericalWarning,match="Dyson") as caught:
        r = z.dyson([1.,g0,g0],[0.,sigma,sigma])
    assert len(caught) == 1
    assert abs(r.value[1]/ref-1) < 1e-15
    assert r.cancellation[1] > 1e16
    assert z.dyson(1e300,1e300).value == -1e-300
    with pytest.raises(ValueError):
        z.dyson(2.,.5)
    if hasattr(z,"matrix_dyson"):
        with pytest.warns(z.ZelenoNumericalWarning,match="Dyson"):
            m = z.matrix_dyson(g0*np.eye(2),sigma*np.eye(2))
        assert abs(m.value[0,0]/ref-1) < 1e-15
        assert m.cancellation > 1e16
        report = z.diagnose_conditioning([0.],[m],1e-7,1e-13)
        assert [f.status for f in report] == [z.Status.passed,z.Status.passed,z.Status.inconclusive]


def test_power_band_physical_endpoints():
    for sign in (-1,1):
        b = z.PowerBand(-sign,sign,0.)
        assert b.continuum(sign*np.nextafter(1.,np.inf)) == 0
        assert b.continuum(sign) == .5
    assert z.PowerBand(-1.,-1e-17,0.).continuum(0) == 0
    assert abs(z.PowerBand(1.,-1e-23,0.).occupation(0)/1e-23-1) < 1e-15
    t = 1e-18
    assert abs(z.PowerBand(-1.,0.,0.).imaginary_time(.5/t,1/t)/t+np.pi/2) < 1e-12


def test_interpolation_at_fermi_level():
    x,y = [-1.,1e-16,1.],[1.,0.,1.]
    s = z.Spectrum(x,y)
    with pytest.warns(z.ZelenoNumericalWarning):
        assert abs(s.continuum(0)/1e-16-1) < 1e-15
    with pytest.warns(z.ZelenoNumericalWarning):
        assert not z.suppression(x,y,0.).suppressed
    with pytest.warns(z.ZelenoNumericalWarning):
        r = z.suppression(x,y,2e-16)
    assert abs(r.left/1e-16+1) < 1e-15 and abs(r.right/1e-16-3) < 1e-15
    if hasattr(z,"MatrixSpectrum"):
        with pytest.warns(z.ZelenoNumericalWarning):
            a = z.MatrixSpectrum(x,[v*np.eye(2) for v in y]).continuum(0)
        np.testing.assert_allclose(a,1e-16*np.eye(2),rtol=1e-15)
    cubic = z.Spectrum([-1.,0.,1.],y,interpolation=z.Interpolation.steffen)
    for w in (-1e-20,1e-20):
        assert abs(cubic.continuum(w)/(2*w*w)-1) < 1e-15
        assert abs(-cubic(w).imag/(2*np.pi*w*w)-1) < 1e-15


def test_suppression_at_the_threshold():
    # Independently rounded distances can sum to more than the panel width.
    x = [-.45891577553833995,.5687411959528937]
    assert z.Spectrum(x,[1.,1.]).continuum(0.) == 1.
    assert z.suppression(x,[1.,1.],1.).suppressed
    x = [-.5652361064811888,.7649988574160256]
    y = [.6347183200005908,.5535794006579958]
    cutoff = z.Spectrum(x,y).continuum(0.).real
    assert z.suppression(x,y,cutoff).left == 0.
    # One step above the central value, the interval must still contain zero.
    x = [-.33073574205486667,.9303846175891505]
    y = [.048569289846958075,.4607696052395662]
    cutoff = np.nextafter(z.Spectrum(x,y).continuum(0.).real,np.inf)
    assert z.suppression(x,y,cutoff).right > 0.
    assert z.suppression([-x[1],-x[0]],y[::-1],cutoff).left < 0.


def test_fourier_origin():
    t = 2.**53
    times = [t,t+2.]
    with pytest.warns(z.ZelenoNumericalWarning,match="Time mesh"):
        assert abs(z.fourier(times,[1.,1.],np.pi/2,t)-4j/np.pi) < 3e-16
    with pytest.warns(z.ZelenoNumericalWarning,match="Time mesh"):
        assert abs(z.TwoTime(times,[[1.,1.],[1.]]).transform(0,np.pi/2)-4j/np.pi) < 3e-16
    # For opposite endpoints the large terms cancel before subtracting origin.
    h = 2.**55
    assert abs(z.fourier([-h,h],[1.,1.],1.,1.)-2*np.sin(h)*np.exp(-1j)) < 1e-15


def test_ordinary_scales_are_quiet():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        s = z.Spectrum([-1.,-1e-20,0.,1e-20,1.],[0.,1.,1.,1.,0.])
        s.occupation(.1)
        s.continuum(0.)
        z.suppression(s.grid,s.density,0.)
        z.fourier([0.,1.],[1.,1.],2.)
        z.dyson(1j,.25)
        z.TransformPlan(s).evaluate([1e-24j,1e20],workers=2)
