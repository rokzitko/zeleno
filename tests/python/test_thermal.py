"""Kernels and noncompact and singular measures, with independent references."""
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("stat",[z.Statistics.boson,z.Statistics.fermion])
def test_higher_moments_and_one_sided_endpoints(stat):
    boson = stat == z.Statistics.boson
    s = z.Spectrum(poles=[z.Pole(.7,1+.2j),z.Pole(-.35,-.3j)])
    beta = 12.
    static = .31j if boson else 0.
    v = [s(1j*z.matsubara(j,beta,stat))-(beta*static if j == 0 else 0)
         for j in range(-10,10+boson)]
    moments = [s.moment(k) for k in range(17)]
    for t in (0.,1e-8,.2,6.,11.99,beta):
        ref = s.boson_time(t,beta,static) if boson else s.imaginary_time(t,beta)
        assert abs(z.iw_to_tau_moments(v,beta,t,moments,stat)-ref) < 3e-14
        assert z.iw_to_tau_moments(v,beta,t,moments[:2],stat) == z.iw_to_tau(v,beta,t,*moments[:2],stat)
    a,b = [z.iw_to_tau_moments(v,beta,t,moments,stat) for t in (0.,beta)]
    assert z.diagnose_jump(a,b,moments[0],stat,1e-13)[0].status == z.Status.passed
    assert z.diagnose_jump(a,b,moments[0]+.01j,stat)[0].status == z.Status.failed


def test_ohmic_continuum_and_degenerate_boson():
    s = z.Spectrum([-1.,0.,1.],[-1.,0.,1.],[z.Pole(0.,0.)],z.Interpolation.steffen)
    for b in (1.,40.,1e5):
        # Integral on the positive half of the band at tau=beta/2.
        with mp.workdps(40):
            ref = -4*mp.quad(lambda u:u/mp.sinh(u),[0,min(b/2,80)])/b**2
        assert abs(s.boson_time(b/2,b,.02)+.02-float(ref)) < 1e-13
    assert z.Spectrum().boson_time(0.,2.,.25) == -.25
    for bad in (z.Spectrum(poles=[z.Pole(0,1)]),z.Spectrum([-1,0,1],[0.,.1,0.])):
        with pytest.raises(ValueError):
            bad.boson_time(0.,2.)


def test_asymmetric_tail_and_signed_inverse_powers():
    s = z.Spectrum([-1.,2.],[0.,0.],[z.Pole(-.2,.3)])
    c = [0.,0.,.6,.2j,-.1]
    with mp.workdps(40):
        for t in (0.,1.e-5,.4,3.):
            def f(e):
                return -(.6+.2j/e-.1/e**2)/e**2 * mp.exp(-t*e)/(1+mp.exp(-3*e))
            tail = mp.quad(f,[-mp.inf,-1])+mp.quad(f,[2,mp.inf])
            actual = z.completed_imaginary_time(s,t,3.,c)
            assert abs(actual-s.imaginary_time(t,3.)-complex(tail)) < 2e-13
    assert abs(z.completed_occupation(s,1/3,c)+actual) < 1e-14
    assert abs(z.completed_occupation(s,0.,c)-(.9-.1j-.1/3)) < 1e-14
    for bad in ([1.],[0.,1.],[]):
        with pytest.raises(ValueError):
            z.completed_occupation(s,0.,bad)


@pytest.mark.parametrize("sign",[-1,1])
def test_square_root_edge_both_orientations(sign):
    band = z.PowerBand(0,sign,-.5)
    assert band.moment(0) == 1
    assert band.moment(3) == pytest.approx(sign/7)
    assert band.occupation(0) == (sign < 0)
    for q in (1e-12,.11,.5,.97,.3+.02j,.7-1e-9j,1.5,-.05,1j):
        with mp.workdps(50):
            w = mp.mpc(q)+(sign*1e-45j if np.isreal(q) else 0j)
            ref = sign*mp.atanh(1/mp.sqrt(w))/mp.sqrt(w)
        actual = band(sign*q)
        assert abs(actual-complex(ref)) < 2e-13*max(1.,abs(actual))
        if np.isreal(q) and 0 < q < 1:
            assert abs(actual.real-complex(ref).real) < 1e-13
            assert actual.imag == pytest.approx(-np.pi*band.continuum(sign*q))
    with pytest.raises(ValueError):
        band(0.)
    with pytest.raises(ValueError):
        z.PowerBand(0,1,-1)


def test_very_concentrated_edge_resolves_thermal_layer():
    p = -.99999
    band = z.PowerBand(0,1,p)
    with mp.workdps(40):
        ref = .5+(p+1)*mp.quad(lambda t:t**p*(1/(1+mp.exp(10*t))-.5),[0,1])
        assert abs(band.occupation(.1)-float(ref)) < 1e-13
    assert band.occupation(0.) == 0.
    assert abs(band.imaginary_time(10.,10.)+float(ref)) < 1e-13
    assert z.PowerBand(0.,-2.,.5)(0.) == 1.5


@pytest.mark.parametrize("p",[-.25,-.01,-1e-14])
def test_vanishing_edge_exponent_and_nearby_pole(p):
    with mp.workdps(55):
        w = mp.mpc(1e-12,1e-15)
        a = mp.mpf(p)+1
        ref = complex(mp.hyp2f1(1,a,a+1,1/w)/w)
    assert abs(z.PowerBand(0,1,p)(complex(w))-ref) < 2e-14*abs(ref)


@pytest.mark.skipif(not hasattr(z,"MatrixSpectrum"),reason="requires Eigen")
def test_matrix_thermal_completion_and_static_term():
    m = np.array([[1.,.2j],[-.2j,.3]])
    zero = 0*m
    s = z.MatrixSpectrum([-1.,0.,1.],[zero]*3)
    np.testing.assert_array_equal(s.boson_time(.5,1.,m),-m)
    c = [zero,zero,m]
    np.testing.assert_allclose(z.matrix_completed_occupation(s,.5,c),m,atol=2e-14,rtol=0)
    np.testing.assert_allclose(z.matrix_completed_imaginary_time(s,2.,2.,c),-m,atol=2e-14,rtol=0)
    # Even exterior and odd Bose kernel cancel at the midpoint.
    np.testing.assert_allclose(z.matrix_completed_boson_time(s,1.,2.,c,m),-m,atol=2e-14,rtol=0)
