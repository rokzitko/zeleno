"""Independent quadratures for an asymmetric band and a discrete level."""
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


steffen = z.Interpolation.steffen


def band(e):
    # Endpoint slopes are the adjacent secants; the maximum has zero derivative.
    t = -e/2 if e < 0 else e
    return 1-2*t**2+t**3


@pytest.mark.parametrize("order", [0, 1, 2])
def test_weighted_cubic_against_quadrature(order):
    x, y = [-2., 0., 1.], [0., 1., 0.]
    factor = 0.3-0.7j
    s = z.Spectrum(x, [v*factor for v in y], [z.Pole(-3., 0.2)], steffen)
    with mp.workdps(55):
        for arg in (-1.6+0.3j, 0.3-0.1j, 2j, 4.5-2j, -1e5j):
            v = mp.mpc(arg)
            ref = mp.quad(lambda e: band(e)*e**order/(v-e), [-2, 0, 1])
            # The direct transform includes up to fifth-degree panels; near
            # the series switch their polynomial terms can cancel.
            actual = z.hilbert(x,y,arg,steffen,order)
            assert actual == pytest.approx(complex(ref), rel=2e-13, abs=1e-22)
            full = factor*ref + mp.mpf('0.2')*(-3)**order/(v+3)
            assert s.weighted(arg,order) == pytest.approx(complex(full), rel=2e-13, abs=1e-22)
        expected = mp.quad(lambda e: band(e)*e**order, [-2, 0, 1])
        assert s.moment(order) == pytest.approx(complex(factor*expected)+.2*(-3)**order, abs=2e-15)


def test_cubic_boundary_limits_and_thermal_sum():
    x, y = [-2., 0., 1.], [0., 1., 0.]
    s = z.Spectrum(x,y,interpolation=steffen)
    with mp.workdps(55):
        for w in (-1.5, 0., 0.5):
            # Subtract a constant over the entire support before quadrature.
            knots = sorted(set([-2., 0., 1., w]))
            principal = mp.quad(lambda e: (band(e)-band(w))/(w-e), knots)
            principal += band(w)*mp.log((w+2)/(1-w))
            expected = complex(principal, -mp.pi*band(w))
            assert abs(s(w)-expected) < 3e-15
            assert abs(s(w+1e-14j)-expected) < 1e-13
            assert abs(s(w-1e-14j)-expected.conjugate()) < 1e-13
            re = z.kramers_kronig(x,-np.pi*np.array(y),[w],interpolation=steffen)
            assert abs(re[0]-expected.real) < 3e-15
        occ = mp.quad(lambda e: band(e)/(1+mp.exp(4*e)), [-2, 0, 1])
        gt = mp.quad(lambda e: -band(e)*mp.exp(-1.5*e)/(1+mp.exp(-4*e)), [-2, 0, 1])
        assert abs(s.occupation(0.25)-complex(occ)) < 1e-14
        assert abs(s.imaginary_time(1.5,4)-complex(gt)) < 1e-14


def test_monotonicity_and_nonuniform_slopes():
    x = [-3., -2., 0., 1e-10, 0.01, 1., 2.]
    y = [0., 1., 4., 3., 3., 0., 1.]
    s = z.Spectrum(x,y,interpolation=steffen)
    # At -2 the derivative of the local parabola is 7/6; the left
    # derivative at -3 is one. Check this interior derivative via a midpoint.
    assert s.continuum(-2.5) == pytest.approx(.5-1/48, abs=1e-15)
    for a,b,lo,hi in zip(x,x[1:],y,y[1:]):
        samples = np.array([s.continuum(w).real for w in np.linspace(a,b,101)])
        assert samples.min() >= min(lo,hi)-1e-15
        assert samples.max() <= max(lo,hi)+1e-15
        assert np.min(np.diff(samples)*np.sign(hi-lo)) >= -1e-15
    np.testing.assert_array_equal([s.continuum(w) for w in x], y)
    assert z.Spectrum(x,y).interpolation == z.Interpolation.linear


def test_tail_bound_and_far_field():
    s = z.Spectrum([-1.,0.,1.],[0.,1.,0.],interpolation=steffen)
    assert abs(s.weighted(1e14,1)*1e28-0.2) < 2e-15
    # A measure concentrated at the radius saturates the geometric bound
    # on the positive real axis; exact binary arithmetic at z=2.
    p = z.Spectrum(poles=[z.Pole(1.,1.)])
    for n in (1, 2, 8, 24, 33):
        a = p.tail(2,n)
        assert abs(a.value-1.) == a.truncation_bound == 2.**(-n)
    with pytest.raises(ValueError):
        s.tail(1j,3)
    for v in (1.1j, 3-4j, -1.5):
        estimate = s.tail(v,8)
        assert abs(estimate.value-s(v)) < estimate.truncation_bound


def test_shifted_weights_preserve_knots_and_poles():
    # Independent quadrature in coordinates relative to the chosen origin.
    m = 1e8
    s = z.Spectrum([m-2,m,m+1], [0,1,0], [z.Pole(m+.5, .2j)], steffen)
    with mp.workdps(55):
        for n in (0, 1, 2, 5):
            moment = mp.quad(lambda x: x**n*band(x), [-2, 0, 1])+.2j*.5**n
            assert abs(s.moment_about(n,m)-complex(moment)) < 2e-15
            if n <= 2:
                for w in (.5+.25j, -8j):
                    ref = mp.quad(lambda x: x**n*band(x)/(w-x), [-2, 0, 1])+.2j*.5**n/(w-.5)
                    assert abs(s.weighted_about(m+w,n,m)-complex(ref)) < 5e-15
    edge = z.Spectrum([m,m+1], [1.,1.], [z.Pole(m,2.)])
    assert abs(edge.weighted_about(m,1,m)+1) < 1e-15
    with pytest.raises(ValueError):
        edge.weighted_about(m,0,m)
    with pytest.raises(ValueError):
        edge.moment_about(1, np.nan)
