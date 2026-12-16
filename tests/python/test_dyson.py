"""Bath and equation-of-motion estimators against independent reference systems."""
import json

import mpmath as mp
import numpy as np
import pytest
import zeleno as z


matrix = pytest.mark.skipif(not hasattr(z, "matrix_dyson"), reason="requires Eigen")


def test_nearly_equal_propagators_preserve_the_represented_difference():
    # Two distinct doubles can have the same rounded reciprocal. Compare
    # with the exact difference for these inputs, not for unrounded data.
    for a, b in [(.1, np.nextafter(.1, 0.)),
                 (.1, np.nextafter(.1, 1.)), (1e-100, 1.00000000001e-100),
                 (1e100, 1.00000000001e100), (.25+.1j, .25+.10000000000001j)]:
        g0, g = complex(-1j*a), complex(-1j*b)
        with mp.workdps(70):
            exact = complex(1/mp.mpc(g0)-1/mp.mpc(g))
        r = z.self_energy(g0,g)
        assert abs(r.value/exact-1.) < 2e-15
        assert r.cancellation > 1e10
    assert z.self_energy(.25j,.25j).value == 0.
    assert np.isinf(z.self_energy(.25j,.25j).cancellation)
    with pytest.raises(ValueError):
        z.self_energy(0.,1.)


@pytest.mark.parametrize("a,g", [
    (3j,-1j/3), (10j,-.1j), (1e8j,-1e-8j), (1.2+.9j,1/(1.2+.9j)),
    (1e308,1e-308), (1.5e308,5e-309), (1e300-1e300j,5e-301+5e-301j),
    (1e308+1e308j,1e308+1e308j), (1.6e308,1.3e308),
    (1e300,1e300), (1e-300,1e-300), (.25-.3j,1.2+.8j), (0.,-.25j),
])
def test_sampled_bath_for_represented_inputs(a,g):
    with mp.workdps(80):
        inverse = 1/mp.mpc(g)
        delta = mp.mpc(a)-inverse
        factor = float((abs(mp.mpc(a))+abs(inverse))/abs(delta))
    r = z.hybridization(a,g)
    assert abs(r.value-complex(delta)) < 3e-15*abs(complex(delta))
    assert abs(r.cancellation/factor-1) < 3e-15
    if hasattr(z,"matrix_hybridization"):
        eye = np.eye(2,dtype=complex)
        m = z.matrix_hybridization(a*eye,g*eye)
        np.testing.assert_allclose(m.value,complex(delta)*eye,rtol=3e-15,atol=0.)
        assert abs(m.cancellation/factor-1) < 3e-15


def test_sampled_bath_preserves_a_small_component_below_the_product_range():
    # The real parts cancel exactly. The imaginary part of zeta is
    # representable although multiplying it by g underflows to zero.
    g = 2.**-600
    a = 1/g+1j*g
    r = z.hybridization(a,g)
    assert r.value == 1j*g and np.isinf(r.cancellation)
    if hasattr(z,"matrix_hybridization"):
        eye = np.eye(2)
        m = z.matrix_hybridization(a*eye,g*eye)
        np.testing.assert_array_equal(m.value,1j*g*eye)
        assert np.isinf(m.cancellation)


def test_input_resolution_of_the_hubbard_atom():
    # Even exact inversion of the two rounded samples gives zero.
    w = 1j*2**27
    with mp.workdps(80):
        g = complex(mp.mpc(w)/(mp.mpc(w)**2-1))
    assert g == 1/w
    r = z.self_energy(1/w,g)
    assert r.value == 0 and np.isinf(r.cancellation)
    assert z.attainable_digits(r.cancellation) == 0
    f, = z.diagnose_cancellation([w.imag],[r],1e8)
    assert f.value is None and f.status == z.Status.inconclusive
    assert "0 decimal digits" in f.note
    s = z.Spectrum.from_poles([z.Pole(-1,.5),z.Pole(1,.5)])
    assert (z.GF.frequency()-z.GF(s).inverse())(w) == 1/w
    assert z.lattice_hybridization(s,w).value == 1/w


def test_attainable_precision_for_sampled_data():
    r = z.self_energy([-1j,-.5j],[-.5j,-.4j])
    f, = z.diagnose_cancellation([1.,2.],r,10)
    assert f.status == z.Status.passed and f.frequency == 2.
    assert f.value == pytest.approx(9.)
    assert z.attainable_digits(f.value) == pytest.approx(-np.log10(9*np.finfo(float).eps))
    assert "14.7 decimal digits" in f.note
    assert z.attainable_digits(1e8,relative_error=1e-10) == pytest.approx(2.)
    assert z.attainable_digits(2.**52) == 0
    assert z.attainable_digits(2.**53) == 0
    for bad in (-1.,np.nan):
        with pytest.raises(ValueError):
            z.attainable_digits(bad)
        with pytest.raises(ValueError):
            z.attainable_digits(1.,bad)


def test_composite_is_the_full_correlator():
    args = dict(hartree=.4, g=-2j, left=1., right=2.)
    assert z.improved_self_energy(**args, composite=-3j) == .4-4j
    assert z.improved_self_energy(**args, irreducible=-3j) == .4-4j
    with pytest.raises(TypeError):
        z.improved_self_energy(**args, composite=-3j, irreducible=-3j)


def test_estimator_comparison_retains_pre_projection_information():
    # Atomic G, F and C with U=2 and equal populations. Perturb one of
    # the two F samples only, leaving the other independently supplied.
    w = np.array([-1.,0.,1.])
    q = w+.1j
    # Round each exact correlator once. Near the upper pole, evaluating
    # q/(q*q-1) in double can already break the identity by >4e-15.
    with mp.workdps(50):
        g = np.array([complex(v/(v*v-1)) for v in map(mp.mpc,q)])
        f = np.array([complex(1/(v-1)) for v in map(mp.mpc,q)])
    a = z.compare_self_energy(w,1.,g,f,f,2*f)
    np.testing.assert_allclose(a.ratio.raw,1+1/q,rtol=3e-15)
    np.testing.assert_allclose(a.symmetric.raw,1+1/q,rtol=3e-15)
    assert a.max_difference < 4e-15 and not a.symmetric.violations
    left = f.copy()
    left[1] = (.2+.1j)*g[1]
    r = z.compare_self_energy(w,1.,g,left,f,2*f,floor=.2)
    assert r.frequency == 0 and r.ratio.frequency == 0
    assert r.ratio.violations == 1 and r.ratio.clipped == 3
    assert r.ratio.minimum_damping == pytest.approx(-.1)
    assert r.ratio.corrected[1] == pytest.approx(.2-.2j)
    np.testing.assert_allclose(r.symmetric.raw,1+2*f-left*f/g,atol=2e-15)
    raw = np.array([.5-.2j,1+.2j,1-.1j])
    scan = z.scan_self_energy(w,raw,.15)
    np.testing.assert_array_equal(raw,scan.raw)
    assert scan.clipped == 2 and scan.violations == 1
    for bad in ([0.,np.nan,1.],[0.,1.]):
        with pytest.raises(ValueError):
            z.compare_self_energy(w,1.,g,f,f,bad)
    with pytest.raises(ValueError):
        z.scan_self_energy(w,raw,-.1)


def test_spectral_estimator_reconstructs_dispersion_after_clipping():
    w = np.array([-4.,-1.,-.25,0.,.25,1.,4.])
    g = np.full(len(w),-1j)
    f = np.full(len(w),1-.5j)
    c = np.full(len(w),-.125j)
    edge = z.KKEndpoint.subtracted
    # The crossover is required; placed beyond the mesh it keeps S_sp throughout.
    with pytest.raises(TypeError):
        z.spectral_self_energy(w,2.,g,f,c,endpoint=edge)
    pure = z.spectral_self_energy(w,2.,g,f,c,crossover=(8.,16.),endpoint=edge)
    np.testing.assert_allclose(np.imag(pure.raw),.125)
    np.testing.assert_array_equal(pure.corrected,[2.]*len(w))
    # The crossover weight is 1/2 at the geometric midpoint.
    r = z.spectral_self_energy(w,2.,g,f,c,crossover=(.25,4.),floor=.01,endpoint=edge)
    im = np.array([-.875,-.375,.125,.125,.125,-.375,-.875])
    assert r.violations == r.clipped == 3
    np.testing.assert_allclose(np.imag(r.raw),im,atol=1e-15)
    expected = np.minimum(im,-.01)
    np.testing.assert_allclose(np.imag(r.corrected),expected,atol=1e-15)
    np.testing.assert_allclose(np.real(r.corrected),z.kramers_kronig(w,expected,w,2.,endpoint=edge))
    with pytest.raises(ValueError,match="edge"):
        z.spectral_self_energy(w,2.,g,f,c,crossover=(.25,4.))
    for bad in ((0.,1.),(1.,1.),(1.,np.inf)):
        with pytest.raises(ValueError,match="crossover"):
            z.spectral_self_energy(w,2.,g,f,c,crossover=bad,endpoint=edge)
    g[0] = 1.
    with pytest.raises(ValueError,match="imaginary"):
        z.spectral_self_energy(w,2.,g,f,c,crossover=(8.,16.),endpoint=edge)
    # On a pure symmetric branch no division by Im G is needed.
    assert np.isfinite(z.spectral_self_energy(w,2.,g,f,c,crossover=(.1,.2),endpoint=edge).raw[0])


def test_spectral_estimator_combines_damping_with_hybridization():
    # Exact correlators of an impurity, G = 1/(w - eps - Delta - Sigma) with
    # Gamma = -Im Delta = 0.1 and a self-energy pole at zero: F = Sigma G and
    # C = Sigma - Sigma_H + Sigma G Sigma. Below the crossover the spectral
    # estimate is -1/(1/|Im Sigma| + 1/Gamma); above it the symmetric
    # estimator recovers Im Sigma exactly.
    w = np.linspace(-2.,2.,81)
    hartree, gamma = .3, .1
    sigma = hartree+.25/(w+.05j)
    g = 1/(w-.2+1j*gamma-sigma)
    f, c = sigma*g, sigma-hartree+sigma*g*sigma
    r = z.spectral_self_energy(w,hartree,g,f,c,crossover=(.5,1.),endpoint=z.KKEndpoint.subtracted)
    low, high = abs(w) < .5, abs(w) >= 1.
    np.testing.assert_allclose(np.imag(r.raw)[low],-1/(1/abs(sigma.imag[low])+1/gamma),rtol=1e-12)
    np.testing.assert_allclose(np.imag(r.raw)[high],sigma.imag[high],rtol=1e-12)
    # At the pole the true damping is 5 but the spectral estimate stays below Gamma.
    assert sigma.imag[40] == pytest.approx(-5.) and -gamma < np.imag(r.raw)[40] < -.098


def test_two_level_bath_and_cancellation():
    # Equal masses at m +/- t are the bonding and antibonding states
    # of a dimer. Eliminating the second site gives Delta=t^2/(z-m).
    for m in (0., .5, -2.):
        dos = z.Spectrum(poles=[z.Pole(m-1, .5), z.Pole(m+1, .5)])
        for w in (.1j, .7-.3j, 1+1e-12j, 1e12j):
            estimate = z.lattice_hybridization(dos, w+m)
            assert abs(estimate.value*w-1.) < 3e-15
            assert estimate.cancellation < 12
    direct = [z.hybridization(1j, -.5j), z.hybridization(2j, -.5j)]
    report = z.diagnose_cancellation([1., 2.], direct, max_cancellation=10)
    assert report[0].status == z.Status.inconclusive
    assert report[0].frequency == 2.
    json.dumps(z.report_dict(report), allow_nan=False)
    with pytest.raises(ValueError):
        z.diagnose_cancellation([1., 2.], direct, np.nan)


def test_asymmetric_continuum_and_normalization():
    # Uniform band with mean 1/2, plus a level at -2. Compare to the
    # logarithmic resolvent with enough digits for direct subtraction.
    dos = z.Spectrum([-1., 2.], [.25, .25], [z.Pole(-2., .25)])
    with mp.workdps(75):
        for w in (1e-10j, .2+.1j, -4-.3j, -1e15j):
            arg = mp.mpc(w)
            g = (mp.log(arg+1)-mp.log(arg-2)+1/(arg+2))/4
            reference = complex(arg+mp.mpf(".125")-1/g)
            actual = z.lattice_hybridization(dos, w)
            assert abs(actual.value/reference-1.) < 5e-14
    # A finite accepted DOS normalization error must not generate a
    # spurious contribution proportional to frequency.
    scaled = z.Spectrum([-1., 1.], [.500001, .500001])
    with pytest.raises(ValueError, match="unit weight"):
        z.lattice_hybridization(scaled, 1j)
    out = z.lattice_hybridization(scaled, 1e12j, normalization_tolerance=1e-5)
    assert abs(out.value*1e12j-1/3) < 3e-16
    with pytest.raises(ValueError):
        z.lattice_hybridization(z.Spectrum([-1., 1.], [.5+.1j, .5-.1j]), 1j)
    with pytest.raises(ValueError):
        z.hybridization(1j, 0.)


def test_large_common_energy_offset():
    # At this offset E^2 and the square of the mean cannot distinguish
    # a bandwidth-scale variance in double precision.
    m = 1e8
    flat = z.Spectrum([m-1, m+1], [.5, .5])
    pair = z.Spectrum(poles=[z.Pole(m-1, .5), z.Pole(m+1, .5)])
    for band, variance in ((flat, 1/3), (pair, 1.)):
        delta = z.lattice_hybridization(band, m+1e12j)
        assert abs(delta.value*1e12j-variance) < 1e-15
        assert delta.cancellation < 2.


@matrix
def test_interacting_impurity_lehmann_estimator():
    # Two interacting spinless orbitals coupled to a third, free level.
    # A complex hopping loop prevents identifying left and right by symmetry.
    h = np.array([[-.7, .1+.2j, .45], [.1-.2j, .3, -.25j], [.45, .25j, .15]])
    c = np.array([[0., 1.], [0., 0.]])
    parity = np.diag([1., -1.])
    eye = np.eye(2)
    d = [np.kron(np.kron(c,eye),eye), np.kron(np.kron(parity,c),eye), np.kron(np.kron(parity,parity),c)]
    h0 = sum(h[i,j]*d[i].T@d[j] for i in range(3) for j in range(3))
    interaction = 1.6*(d[0].T@d[0])@(d[1].T@d[1])
    energies, u = np.linalg.eigh(h0+interaction)
    p = np.exp(-3.2*(energies-energies.min()))
    p /= sum(p)
    electrons = d[:2]
    q = [a@interaction-interaction@a for a in electrons]
    ops = np.array([u.conj().T@a@u for a in electrons+q])
    def correlator(kernel):
        return np.einsum("imn,jmn,mn->ij", ops, ops.conj(), kernel)
    weight = p[:,None]+p[None,:]
    hartree = correlator(weight)[2:,:2]
    for w in (-1.3+.1j, 1j, 2.2-.3j):
        block = correlator(weight/(w+energies[:,None]-energies[None,:]))
        g, left, right, composite = block[:2,:2], block[2:,:2], block[:2,2:], block[2:,2:]
        g0 = np.linalg.inv(w*np.eye(3)-h)[:2,:2]
        reference = np.linalg.inv(g0)-np.linalg.inv(g)
        estimate = z.matrix_improved_self_energy(hartree, g, left, right, composite)
        assert np.linalg.norm(left-right) > .001
        assert np.linalg.norm(right-left.conj().T) > .001
        np.testing.assert_allclose(estimate.value, reference, rtol=0, atol=3e-14)
        np.testing.assert_allclose(z.matrix_self_energy(g0, g).value, reference, rtol=0, atol=3e-15)
        zeta = w*np.eye(2)-h[:2,:2]-estimate.value
        bath = z.matrix_hybridization(zeta, g)
        np.testing.assert_allclose(bath.value, np.outer(h[:2,2], h[2,:2])/(w-h[2,2]), rtol=0, atol=3e-14)


@matrix
def test_sampled_bath_with_different_orbital_scales():
    # G zeta would overflow in the first column. Both tiny diagonal
    # residuals and the off-diagonal entry must survive independently.
    d, scale = 2.**-28, 2.**600
    g = (1-d)*scale*np.eye(2)
    a = (1+d)/scale*np.eye(2,dtype=complex)
    a[1,0] = 1j*scale
    r = z.matrix_hybridization(a,g)
    expected = -d*d/(1-d)/scale
    np.testing.assert_allclose(r.value.diagonal(),expected,rtol=1e-15,atol=0.)
    assert r.value[1,0] == 1j*scale and r.value[0,1] == 0.
    assert r.cancellation == 1.


@matrix
@pytest.mark.parametrize("exponent", [0,-960,960])
def test_noncommuting_sampled_bath_near_inverse(exponent):
    # Round the complex inverse, then perturb just one entry by one ulp.
    # The entire matrix signal is at the scale of input roundoff.
    scale = 2.**exponent
    g = np.array([[.4-.7j,-.1j],[.2+.05j,-.4-1.1j]])*scale
    with mp.workdps(90):
        inverse = mp.matrix(g.tolist())**-1
        a = np.array(inverse.tolist(),complex)
        a[0,1] = complex(np.nextafter(a[0,1].real,1.),a[0,1].imag)
        ref = np.array((mp.matrix(a.tolist())-inverse).tolist(),complex)*scale
    result = z.matrix_hybridization(a,g)
    # Measure norms in rescaled units so neither squared norm overflows.
    norm = np.linalg.norm
    assert norm(result.value*scale-ref) < 5e-15*norm(ref)
    factor = (norm(a*scale)+norm(np.array(inverse.tolist(),complex)*scale))/norm(ref)
    assert abs(result.cancellation/factor-1) < 5e-15
    assert result.reciprocal_condition > .4 and result.relative_residual < 1e-15
    report = z.diagnose_conditioning([0.],[result],1e-8,1e-14,1e6)
    assert "0 decimal digits" in report[2].note


@matrix
def test_noncommuting_lattice_bath():
    # Fourier sectors of a two-site ring. Eliminate one whole site
    # independently, without using any of the averaged lattice quantities.
    onsite = np.array([[0, .5j], [-.5j, .75]])
    t = np.array([[.25, .25+.5j], [.25-.5j, -.25]])
    direct, stable = [], []
    frequencies = [1., 1e8, 1e12]
    for w in frequencies:
        zeta = 1j*w*np.eye(2)-onsite
        plus, minus = np.linalg.inv(zeta-t), np.linalg.inv(zeta+t)
        g, odd = (plus+minus)/2, (plus-minus)/2
        reference = t@np.linalg.solve(zeta,t)
        direct.append(z.matrix_hybridization(zeta,g))
        stable.append(z.matrix_lattice_hybridization(g,t@odd,odd@t,t@g@t))
        assert np.linalg.norm(stable[-1].value-reference) < 2e-15*np.linalg.norm(reference)
        if w == 1.:
            # A common noncommuting onsite shift cancels out of the bath.
            a, b = onsite+t, onsite-t
            shifted = z.matrix_lattice_hybridization(
                g, (a@plus+b@minus)/2, (plus@a+minus@b)/2, (a@plus@a+b@minus@b)/2)
            np.testing.assert_allclose(shifted.value, reference, rtol=0, atol=5e-16)
    for estimates in (direct, stable):
        report = z.diagnose_conditioning(frequencies, estimates, 1e-8, 1e-14, 1e6)
        assert report[0].status == report[1].status == z.Status.passed
        assert report[2].status == (z.Status.inconclusive if estimates is direct else z.Status.passed)
    assert direct[-1].cancellation > 1e15
    assert stable[-1].cancellation < 2.


@matrix
def test_mesh_conditioning_and_rank_loss():
    unit = np.eye(2)
    inputs = [unit*.5, np.diag([1.-1e-11, .5])]
    values = [z.matrix_dyson(unit, sigma) for sigma in inputs]
    report = z.diagnose_conditioning([0., .25], values, min_rcond=1e-7, max_residual=1e-13)
    assert report[0].status == z.Status.inconclusive and report[0].frequency == .25
    assert report[1].status == z.Status.passed
    with pytest.raises(ValueError):
        z.diagnose_conditioning([], [], 1e-7, 1e-13)
    with pytest.raises(ValueError):
        z.matrix_self_energy(unit, np.ones((2,2)))
    with pytest.raises(ValueError):
        z.matrix_improved_self_energy(unit, unit, np.ones((2,3)), unit, unit)
