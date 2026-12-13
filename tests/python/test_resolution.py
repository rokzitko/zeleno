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
