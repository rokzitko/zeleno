"""Exterior spectral densities, not a series for the propagator."""
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


@pytest.mark.parametrize("power", [1,2,3,4,16])
def test_exterior_on_both_rims_and_imaginary_axis(power):
    a,b = -2.,3.
    coefficients = [.3]+[0.]*(power-1)+[.4]
    s = z.Spectrum([a,0,b],[.1,.2,.05],[z.Pole(.25,.125)],z.Interpolation.steffen)
    with mp.workdps(50):
        for arg in (-4.,-1.99,-.1,0.,.6,2.7,4.,.2j,-.2j,3-.3j,10j):
            v = mp.mpc(arg)
            # Subtract the constant on the full line, then substitute
            # u=1/E. Subtract the integrand numerator at a real PV pole.
            ref = mp.mpf(.3)*(-mp.j*mp.pi*(1 if v.imag >= 0 else -1)
                              -mp.log(v-a)+mp.log(v-b))
            for edge in (a,b):
                sign = mp.sign(edge)
                q = v/edge
                pole = not q.imag and q.real > 1
                c = (1/q)**(power-1) if pole else 0
                def integrand(u):
                    if q*u == 1:
                        return (power-1)*c
                    return (u**(power-1)-c)/(q*u-1)
                integral = mp.quad(integrand,[0,1])
                if pole:
                    integral += c*(mp.log(q-1)-sign*mp.j*mp.pi)/q
                ref += sign*mp.mpf(.4)*integral/mp.mpf(edge)**power
            r = z.completed_transform(s,arg,coefficients,constant=.07)
            assert abs(r.exterior-complex(ref)) < 3e-15
            assert abs(r.value-(.07+s(arg)+complex(ref))) < 4e-15


def test_matched_edges_and_jump():
    # A=1 inside, 1/E^2 outside. At the positive join the finite
    # real part is log(2)+1 + (1-log(2)) = 2.
    for method in (z.Interpolation.linear,z.Interpolation.steffen):
        s = z.Spectrum([-1,0,1],[1,1,1],[z.Pole(2,.25)],method)
        for e in (-1.,1.):
            r = z.completed_transform(s,e,[0,0,1])
            assert r.exterior is None
            expected = 2*e-1j*np.pi+.25/(e-2)
            assert abs(r.value-expected) < 2e-15
            assert abs(z.completed_transform(s,e+1e-20j,[0,0,1]).value-expected) < 3e-14
            with pytest.raises(ValueError,match="jump"):
                z.completed_transform(s,e,[0,0,.99])
        with pytest.raises(ValueError,match="pole"):
            z.completed_transform(s,2,[0,0,1])


def test_constant_exterior_small_argument_and_far_field():
    s = z.Spectrum([-2,2],[0,0])
    for w in [1e-18,1e-18j]:
        r = z.completed_transform(s,w,[.3,0,.4])
        assert abs(r.exterior/w+1/3) < 1e-15
    # The constant on both sides is summed with a symmetric cutoff.
    for w in [1e100j,1e100,-1e100]:
        r = z.completed_transform(s,w,[0,0,.4])
        assert abs(w*r.value-.4) < 2e-15
    for v in [0.,1.2j,-2.,2.,-3.,3.]:
        r = z.completed_transform(z.Spectrum([-2,2],[.4,.4]),v,[.4])
        assert abs(r.value+.4j*np.pi) < 2e-15
    for tail in ([], [1j,np.nan], [0.]*18):
        with pytest.raises(ValueError):
            z.completed_transform(s,0,tail)
    for data in (z.Spectrum(),z.Spectrum([0,2],[1,1])):
        with pytest.raises(ValueError):
            z.completed_transform(data,1,[.1])


@pytest.mark.skipif(not hasattr(z,"MatrixSpectrum"),reason="requires Eigen")
def test_completion_of_noncommuting_matrices():
    a = np.array([[1,.2j],[-.2j,2]])
    b = np.array([[1,.3],[.3,.2]])
    s = z.MatrixSpectrum([-2,0,3],[.1*a,.2*b,.3*a],[z.MatrixPole(1,b)])
    for v in (.25,3.5,.4j):
        r = z.matrix_completed_transform(s,v,[.01*a,0*a,.04*b],constant=b)
        np.testing.assert_allclose(r.value,b+s(v)+r.exterior,atol=2e-15,rtol=0)
        if np.isreal(v):
            ref = s.continuum(v) if v < 3 else .01*a+.04*b/v**2
            np.testing.assert_allclose(z.damping(r.value)/np.pi,ref,atol=2e-15,rtol=0)
        else:
            partner = z.matrix_completed_transform(s,-v,[.01*a,0*a,.04*b],constant=b)
            np.testing.assert_allclose(partner.value,r.value.conj().T,atol=2e-15,rtol=0)
    with pytest.raises(ValueError):
        z.matrix_completed_transform(s,.1j,[np.eye(3)])
