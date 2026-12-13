"""Logarithmic van Hove singularities: exact transforms and independent integrals."""
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("m",[1,2])
def test_log_transform(m):
    # Expanding 1/(z-E) at infinity gives m! Li_{m+1}(1/z).
    # An interior knot and a restricted window change the panel width,
    # but not the energy scale in the logarithm.
    b = z.Band([0,.25,1],[1]*3,left_log=m)
    a = z.Spectrum.from_bands([b])
    assert a.continuum(1.) == 0.
    for fn in (a,a.continuum):
        with pytest.raises(ValueError,match="Divergent"):
            fn(0.)
    with mp.workdps(55):
        for w in [1e-10,.0625,.25,.6,1.,1.3,-.05,.01+.02j,.03-.01j,.8-.01j,3j]:
            ref = complex(mp.factorial(m)*mp.polylog(m+1,1/mp.mpc(w)))
            assert a(w) == pytest.approx(ref,rel=5e-14)
            assert a.reflected()(-w) == pytest.approx(-ref if np.imag(w) else -ref.conjugate(),rel=5e-14)
            lo,hi = a.restrict(0,.15),a.restrict(.15,1)
            assert lo(w)+hi(w) == pytest.approx(ref,rel=5e-14)
        for k in (0,1,7,32):
            assert a.moment(k) == pytest.approx(float(mp.factorial(m))/(k+1)**(m+1),rel=2e-14)
    assert a.weighted(0.,1) == pytest.approx(-a.moment(0),abs=1e-14)
    assert a.weighted(0.,2) == pytest.approx(-a.moment(1),abs=1e-14)
    assert abs(a.tail(6j,12).value-a(6j)) <= a.tail(6j,12).truncation_bound


@pytest.mark.parametrize("m",[1,2])
def test_saddle_step(m):
    a = z.Spectrum.from_bands([z.Band([0,1],[1,1],left_log=m)])
    s = a+a.reflected()
    # The radial log^(m+1) terms cancel. Test Re and Im independently.
    w = np.array([-1e-200,1e-200])
    l = -np.log(abs(w))
    re = np.sign(w)*np.pi**2*(.5 if m == 1 else l)
    with pytest.warns(z.ZelenoNumericalWarning,match="Band threshold"):
        for v in (s(w),z.TransformPlan(s).evaluate(w,2)):
            np.testing.assert_allclose(v.real,re,rtol=3e-15)
            np.testing.assert_allclose(v.imag,-np.pi*l**m,rtol=3e-15)
        np.testing.assert_allclose(z.KramersKronigPlan(-np.pi*s).evaluate(w),re,rtol=3e-15)
        assert s(1e-200j).real == 0.


@pytest.mark.parametrize("p,q,m,n",[(-.99999,0,2,0),(-.5,.5,1,2),(.25,-.5,2,1),(0,0,1,1)])
def test_beta_derivatives(p,q,m,n):
    s = z.Spectrum.from_bands([z.Band([0,1],[1,1],p,q,left_log=m,right_log=n)])
    with mp.workdps(45):
        for k in (0,1,3):
            ref = (-1)**(m+n)*mp.diff(mp.beta,(mp.mpf(p)+k+1,mp.mpf(q)+1),(m,n))
            assert s.moment(k) == pytest.approx(float(ref),rel=4e-14)
    assert s(.3).imag == pytest.approx(-np.pi*s.continuum(.3).real,rel=5e-15)
    if m and n:
        assert s.continuum(0) == s.continuum(1) == 0


def test_log_soft_onset():
    # A zero of the opposite logarithm compensates the near-1/E divergence.
    p = -.99999
    a = z.Spectrum.from_bands([z.Band([0,1],[1,1],p,right_log=1)])
    with mp.workdps(45):
        for x in [0.,1e-10,1e-6]:
            if x == 0:
                ref = -(mp.digamma(1+p)+mp.euler)/p
            else:
                w = mp.mpf(x)
                rho = lambda u: -u**p*mp.log1p(-u)
                pv = mp.quad(lambda u:(rho(u)-rho(w))/(w-u),[0,w,.001,1])
                ref = pv+rho(w)*(mp.log(w/(1-w))-1j*mp.pi)
            assert a(x) == pytest.approx(complex(ref),rel=4e-14)
    b = z.Spectrum.from_bands([z.Band([0,1],[1,1],p,right_log=2)])
    x = 1e-200
    with mp.workdps(45):
        expected = float(mp.mpf(x)**(mp.mpf(p)+2))
    assert b.continuum(x) == pytest.approx(expected,rel=2e-14,abs=0)
    assert b(x).imag == pytest.approx(-np.pi*expected,rel=2e-14,abs=0)
    # At a subnormal distance the leading E^(1+p) onset gives the
    # entire nonconstant part to binary64 accuracy.
    with mp.workdps(45), pytest.warns(z.ZelenoNumericalWarning,match="subnormal distance"):
        alpha = 1+mp.mpf(p)
        for w in [1e-320,1e-320j]:
            ref = -(mp.digamma(alpha)+mp.euler)/p + mp.pi/mp.sin(mp.pi*alpha)*mp.exp(
                alpha*(mp.log(mp.mpc(w))-1j*mp.pi))
            assert a(w) == pytest.approx(complex(ref),rel=2e-13)


def test_complex_log_thermal_and_weighted():
    a = z.Spectrum.from_bands([z.Band([0,2],[1-.5j,2+1j],.5,left_log=1)])
    with mp.workdps(45):
        def integral(kernel):
            return complex(mp.quad(lambda e: (1-.5j+(.5+.75j)*e)*mp.sqrt(e)*mp.log(2/e)*kernel(e),[0,2]))
        for w in [.01+.02j,.7j]:
            assert a.weighted_about(w,2,.4) == pytest.approx(integral(lambda e:(e-.4)**2/(w-e)),rel=4e-14)
        assert a.occupation(.25) == pytest.approx(integral(lambda e:1/(1+mp.exp(4*e))),rel=4e-14)
        assert a.imaginary_time(.2,3) == pytest.approx(
            integral(lambda e:-mp.exp(-.2*e)/(1+mp.exp(-3*e))),rel=4e-14)
        assert a.boson_time(.2,3) == pytest.approx(
            integral(lambda e:mp.exp(-.2*e)/mp.expm1(-3*e)),rel=4e-14)
    # The analytic log panel also handles complex cubic polynomials.
    s = z.Spectrum.from_bands([z.Band([0,.25,1],[1j,1+.2j,2-1j],interpolation=z.Interpolation.steffen,left_log=2)])
    w = .01-.02j
    ref = (w-.4)**2*s(w)-(w-.4)*s.moment(0)-s.moment_about(1,.4)
    assert s.weighted_about(w,2,.4) == pytest.approx(ref,rel=3e-14)


def test_log_reconstruction_and_gap():
    with pytest.raises(ValueError):
        z.Band([0,1],[1,1],left_log=3)
    a = z.Spectrum.from_bands([z.Band([0,1],[.8,1.2],left_log=1)])
    fit = z.reconstruct_spectrum(a,[1.,.25]).spectrum
    np.testing.assert_allclose(fit.bands[0].density,[1,1],atol=2e-14,rtol=0)
    assert fit.continuum(.1) == pytest.approx(np.log(10),rel=2e-14)
    plus = fit.shifted(1)
    pole, = z.bound_states(0,plus+plus.reflected(),-1,1)
    # Integral of -log(t)/(1+t)^2 from 0 to 1 equals log(2).
    assert pole.energy == 0
    assert pole.weight == pytest.approx(1/(1+2*np.log(2)),rel=2e-14)


@pytest.mark.skipif(not hasattr(z,"MatrixSpectrum"),reason="requires Eigen")
def test_log_nambu_reflection():
    eye = np.eye(2)
    a = z.MatrixSpectrum.from_bands([z.MatrixBand([0,1],[.5*eye]*2,left_log=1)])
    b = z.MatrixSpectrum.from_bands([z.MatrixBand([-1,0],[.5*eye]*2,left_log=1)])
    with pytest.raises(ValueError,match="reflection paired"):
        z.reconstruct_matrix_spectrum(a+b,[eye],nambu=True)
    s = a+a.particle_hole()
    fit = z.reconstruct_matrix_spectrum(.9*s,[eye],nambu=True).spectrum
    np.testing.assert_allclose(fit.moment(0),eye,atol=2e-14)
    np.testing.assert_allclose(fit.occupation(.25),.5*eye,atol=2e-14)
    np.testing.assert_allclose(z.damping(s(-.25)),np.pi*np.log(2)*eye,atol=2e-14)
