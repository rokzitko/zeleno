"""Independent limits for nodes, local diagrams, compression and matrix baths."""
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


def line(e, w=1.):
    return z.Spectrum.from_poles([z.Pole(e,w)])


def pseudogap(r):
    half = z.Spectrum.from_bands([z.Band([0,1],[(r+1)/2]*2,r)])
    return half+half.reflected()


@pytest.mark.parametrize("r", [.5,.9,1.,1.1,1.5,2.,3.])
def test_soft_zero_inverse_and_dyson(r):
    s = pseudogap(r)
    root, = z.embedded_zeros(s)
    w = max(0.,(r-1)/(r+1))
    assert root.left_power == root.right_power == r
    assert root.weight == pytest.approx(w,abs=3e-15)
    g, x = z.GF(s), z.GF.frequency()
    for expr, pole, mass in [(x-g.inverse(), w, (r+1)/(r+3)), ((x-g).inverse(), w/(1+w), 1.)]:
        h = expr.decompose_adaptive()
        assert h.spectrum.pole_weight(-.1,.1) == pytest.approx(pole,abs=3e-15)
        assert h.spectrum.moment(0) == pytest.approx(mass,rel=3e-5)
        for arg in [.01j,.4+.5j,2j]:
            assert h(arg) == pytest.approx(expr(arg),rel=4e-5)


def test_marginal_knot_and_edge(tmp_path):
    s = z.Spectrum([-1,0,1],[1,0,1])
    inv = z.GF(s).inverse().decompose_adaptive()
    assert not inv.spectrum.poles
    eta = 1e-16
    assert eta*inv(1j*eta).imag == pytest.approx(1/np.log1p(eta**-2),rel=2e-5)
    for op in (s,z.TransformPlan(s),pseudogap(1.)):
        w = 1e-25
        assert op(w)/w == pytest.approx(2*np.log(w)-1j*np.pi,abs=1e-12)
        assert op(1j*w).imag/w == pytest.approx(2*np.log(w),abs=1e-12)
    log = -np.log1p(eta**-2)
    assert inv.derivative(1j*eta)*eta**2 == pytest.approx((log+2)/log**2,rel=2e-5)
    for w in (1e-5,.1,.4):
        scale = np.log(w*w/(1-w*w))
        assert inv.spectrum.continuum(w) == pytest.approx(-1/w/(scale**2+np.pi**2),rel=3e-5)
    assert not z.embedded_zeros(s+line(0,.01))
    assert not z.embedded_zeros(s+line(.3,.01))
    # At the lower threshold G(0)=-3/2 for A=3 E^2.
    edge = z.Spectrum.from_bands([z.Band([0,1],[3,3],2.)])
    root, = z.embedded_zeros(edge,level=1.5)
    assert np.isinf(root.left_power) and root.weight == pytest.approx(.25)
    with pytest.raises(RuntimeError,match="detuning"):
        z.embedded_zeros(edge,level=np.nextafter(1.5,2.))
    den = z.GF.frequency()-1.5-z.GF(edge)
    for expr in (den,den.decompose()):
        assert expr(1e-25)/1e-25 == pytest.approx(4.,abs=2e-14)
    h = den.inverse().decompose_adaptive()
    assert h.spectrum.pole_weight(0,.1) == pytest.approx(.25)
    assert h.spectrum.moment(0) == pytest.approx(1.,rel=1e-5)
    for suffix in (".txt",".h5"):
        path = tmp_path/("inverse"+suffix)
        z.write_spectrum(path,inv.spectrum)
        assert z.read_spectrum(path).moment(0) == inv.spectrum.moment(0)


@pytest.mark.parametrize("r",[.99,1.01])
def test_slow_inverse_crossover(r):
    s = pseudogap(r)
    h = z.GF(s).inverse().decompose_adaptive()
    assert h.spectrum.pole_weight(-.1,.1) == pytest.approx(-max(0.,(r-1)/(r+1)),abs=3e-15)
    assert h.spectrum.moment(0) == pytest.approx(-(r+1)/(r+3),rel=2e-5)
    # Substitute t=E² in the positive-energy half of the spectral integral.
    with mp.workdps(40):
        a = (mp.mpf(r)+1)/2
        for eta in [1e-4,1e-16]:
            y = float(mp.hyp2f1(1,a,a+1,-1/mp.mpf(eta)**2)/eta)
            assert s(1j*eta).imag/y == pytest.approx(-1.,abs=2e-13)
            assert h(1j*eta).imag*y == pytest.approx(1.,rel=5e-5)
            # Integration by parts gives z G' = r G + (1+r) z/(1-z²).
            slope = (1+r)/(1+eta**2)-r*y/eta
            assert z.GF(s).derivative(1j*eta) == pytest.approx(slope,rel=2e-13)


@pytest.mark.parametrize("r",[.99,.999999,1.,1.000001,1.01])
def test_shifted_pseudogap(r):
    e = .25
    g = z.GF(pseudogap(r).shifted(e))
    h = g.inverse().decompose_adaptive()
    assert h.spectrum.moment(0) == pytest.approx(-(r+1)/(r+3),rel=2e-5)
    assert h(e+.01j)*g(e+.01j) == pytest.approx(1.,rel=2e-5)
    if r != 1.:
        # Inside the power-law crossover the frequency offset can be
        # smaller than one ulp of the real energy. Integrate in E-e.
        with mp.workdps(45):
            a = (mp.mpf(r)+1)/2
            for eta, tol in [(1e-12,2e-6),(1e-16,2e-9),(1e-18,2e-9),(1e-25,2e-6)]:
                y = float(mp.hyp2f1(1,a,a+1,-1/mp.mpf(eta)**2)/eta)
                assert h(e+1j*eta)*y == pytest.approx(1j,abs=tol)
    # Different factorizations meet inside a smooth continuum.
    joins = {w for b in h.spectrum.bands if len(b.grid) == 2 for w in b.window if w != e}
    assert len(joins) == 2
    for w in joins:
        assert h(w)*g(w) == pytest.approx(1.,rel=2e-5)


def test_integrable_inverse_log():
    s = z.Spectrum.from_bands([z.Band([0,1],[1.,1.],-1,left_log=-2)])
    for h in (1.,.05,1e-25):
        assert s.weight(0,h) == pytest.approx(1/(1-np.log(h)),abs=3e-14)
    assert s.integrate(lambda x: 1) == pytest.approx(1.,abs=2e-14)
    assert s.reflected()(-.2j) == pytest.approx(-s(.2j))
    assert s(.3).imag == pytest.approx(-np.pi/.3/(1-np.log(.3))**2,abs=1e-12)
    assert (s+s.reflected().shifted(2))(1.) == pytest.approx(-1j*np.pi,abs=1e-13)
    with pytest.raises(ValueError,match="spectral jump"):
        (s+(1+1e-12)*s.reflected().shifted(2))(1.)
    # Finite part at x=.3: subtract f(x)+f'(x)(E-x) before integrating
    # -f(E)/(x-E)^2 with 50 digits. The imaginary part is -pi f'(x).
    ref = -.7700487006693227+.6650601657613982j
    assert z.GF(s).derivative(.3) == pytest.approx(ref,abs=2e-13)
    assert z.GF(s).derivative(.3+1e-12j) == pytest.approx(ref,abs=2e-11)
    # 55-digit quadrature in t=log(eta/E), split at t=0.
    with pytest.warns(z.ZelenoNumericalWarning,match="Band threshold"):
        assert 1e-80*s(1e-80j) == pytest.approx(-4.580361461701634e-5-.005399499045308527j,abs=3e-16)
    with pytest.raises(ValueError):
        z.Band([0,1],[1,1],-1)


@pytest.mark.parametrize("p",[1.5,2.,3.])
def test_one_linear_side_of_a_zero(p):
    # Integral of A(E)/E on each half has unit magnitude and opposite sign.
    s = z.Spectrum.from_bands([z.Band([-1,0],[1,1],right_power=1),
                               z.Band([0,1],[p,p],left_power=p)])
    root, = z.embedded_zeros(s)
    assert root.weight == 0 and root.right_power == p
    h = z.GF(s).inverse().decompose_adaptive()
    assert not h.spectrum.poles
    for w in (-.02,.02,.1j):
        assert h(w) == pytest.approx(1/s(w),rel=4e-5)


def test_particle_and_pair_channels():
    beta = 5.
    a = line(.2)
    f = 1/(1+np.exp(1))
    for r in (z.particle_hole(a,a,1/beta),z.particle_pair(a,a.reflected(),1/beta)):
        assert not r.spectrum.poles
        assert r.static_weight == pytest.approx(f*(1-f))
        assert r.spectrum.boson_time(.1,beta,r.static_weight) == pytest.approx(-f*(1-f))
    for fun,x,y in [(z.particle_hole,-.2,.3),(z.particle_pair,.2,.3)]:
        r = fun(line(x),line(y),.2)
        p, = r.spectrum.poles
        assert p.energy == .5
        assert p.weight == pytest.approx(1-f-1/(1+np.exp(1.5)))
    # The Fermi factors at 0 and 1e-20 both round to one half.
    p, = z.particle_hole(line(0),line(1e-20),1.).spectrum.poles
    assert p.weight.real == pytest.approx(2.5e-21,abs=1e-35)
    p = z.particle_hole(z.Spectrum([-1,1],[.5,.5]),line(0),0.)
    assert p.spectrum.continuum(-.1) == -.25
    assert p.spectrum.continuum(.1) == .25


def test_second_order_and_boson():
    s = line(.3)
    f = 1/(np.exp(1.5)+1)
    p, = z.second_order(s,s,s,3.,.2).poles
    assert p.energy == .3
    assert p.weight == pytest.approx(9*f*(1-f))
    # Mixed bath: unit mass, exact half filling, separated thresholds.
    mixed = z.Spectrum([-1,1],[.25,.25],[z.Pole(0,.5)])
    h = z.second_order(mixed,mixed,mixed,2.,0.,rtol=2e-4)
    assert h.moment(0) == pytest.approx(1.,abs=2e-4)
    assert h.pole_weight(-.1,.1) == .125
    phonon = line(1)+line(-1,-1)
    h = z.fermion_boson(s,phonon,.2,static_weight=.2)
    n = 1/np.expm1(5.)
    np.testing.assert_allclose([p.weight for p in h.poles],[n+f,.2,n+1-f],rtol=1e-14)
    ramp = z.Spectrum([-1,0,1],[-1,0,1])
    v = z.fermion_boson(line(0),ramp,.2)
    for x in (-.6,0.,.1):
        assert v.continuum(x) == pytest.approx(x/2/np.tanh(x/.4) if x else .2,rel=1e-5)
    with pytest.raises(ValueError):
        z.fermion_boson(s,line(0),.2)


def test_pick_and_support():
    points = np.array([1j,3j])
    g = np.array([-.5j,-.1j])
    p = z.check_causality(points,g)
    assert p.status == z.Status.failed
    assert p.value == pytest.approx(np.linalg.eigvalsh([[.5,.15],[.15,1/30]])[0])
    assert z.check_causality(points,g,[.03,.03]).status == z.Status.inconclusive
    assert z.check_causality(points,1/points).status == z.Status.passed
    for m in ([1,0,-.01],[1,2],[1,0,2],[1,1j]):
        assert any(p.status == z.Status.failed for p in z.check_moments(m,(-1,1)))
    assert all(p.status == z.Status.passed for p in z.check_moments([1,0,1,0,1],(-1,1)))
    g = z.GF(line(1))
    report = z.check_samples(g,[0.,1j],[-1.,-.51-.5j],[0,.001])
    assert [p.status for p in report] == [z.Status.passed,z.Status.failed]
    with pytest.raises(ValueError):
        z.check_causality([0.],[1.])


def test_analytic_operations():
    x = z.GF.frequency()
    g = z.GF(line(.5,1+2j),.2j)
    w = .1+.7j
    for v in (w,w+1e-15,w.conjugate()):
        assert g.divided_difference(w,v) == pytest.approx(-(1+2j)/(w-.5)/(v-.5),abs=2e-15)
    y = (x*x+1).inverse()
    assert y.derivative(w) == pytest.approx(-2*w/(w*w+1)**2)
    assert g.adjoint()(w) == pytest.approx(g(w.conjugate()).conjugate())
    assert g.reflected()(w) == pytest.approx(g(-w))
    assert g.inverse().derivative(.5) == pytest.approx(1/(1+2j))
    assert g.inverse().divided_difference(w,.5) == pytest.approx(1/g(w)/(w-.5))
    assert g(x*x).derivative(w) == pytest.approx(-2*w*(1+2j)/(w*w-.5)**2)
    pole = z.GF(line(.5))
    np.testing.assert_allclose((pole*pole).high_frequency(4),[0,0,0,1,1,.75])
    with pytest.raises(ValueError,match="higher-order"):
        (pole*pole).decompose()
    flat = z.GF(z.Spectrum([-1,1],[.5,.5]))
    for u in (.2,.01j,1.00001+1e-7j,20j):
        assert flat.derivative(u) == pytest.approx(1/(1-u)/(1+u),rel=2e-13)
    arc = z.GF(z.Spectrum.from_bands([z.Band([-1,1],[1.,1.],-.5,-.5)]))
    assert arc.derivative(.2) == pytest.approx(-.2j*np.pi/.96**1.5,abs=1e-13)
    grid = np.array([-1.,0.,.3,1.])
    smooth = z.GF(z.Spectrum(grid,1+grid+.5*grid**2,interpolation=z.Interpolation.steffen))
    assert smooth.derivative(0.).imag == pytest.approx(-np.pi,abs=1e-14)
    with pytest.raises(ValueError,match="kink"):
        z.GF(z.Spectrum(grid,1+grid+.5*grid**2)).derivative(0.)
    # An individual soft edge has an O(1) background. It cancels in
    # the divided difference, even far below the spacing of that value.
    ramp = z.GF(z.Spectrum.from_bands([z.Band([0,1],[1.,1.],1.)]))
    v = 1e-25
    assert ramp.divided_difference(v,0.) == pytest.approx(np.log(v)-1j*np.pi,abs=2e-13)
    assert ramp.divided_difference(2*v,v) == pytest.approx(np.log(4*v)-1j*np.pi,abs=2e-13)
    # Splitting off the endpoint value -1/p would be ill-conditioned here.
    weak = z.Spectrum.from_bands([z.Band([0,1],[1.,1.],1e-10)])
    assert weak(1e-10j) == pytest.approx(-23.02585090338984-1.5707963230780044j,abs=2e-13)


def test_compression_bounds():
    points = [.3j,.8+.15j,-2+.25j]
    s = pseudogap(.5)+line(0,.1)
    result = z.compress(s,points,1e-3,temperature=.2)
    c = result.spectrum
    assert c.pole_weight(0,1e-10) == .1
    assert max(result.bounds) <= .001
    assert np.all(abs(s(points)-c(points)) <= np.array(result.bounds)+2e-14)
    assert abs(s.occupation(.2)-c.occupation(.2)) <= result.occupation_bound <= .001
    lines = z.Spectrum.from_poles([z.Pole(x,.01) for x in np.linspace(-1,1,100)])
    compressed = z.compress(lines,[],.01,temperature=.7,preserve_poles=False).spectrum
    assert len(compressed.poles) < 10
    assert compressed.moment(1) == pytest.approx(0.,abs=1e-14)
    with pytest.raises(RuntimeError):
        z.compress(s,points,1e-8,max_poles=3)
    with pytest.raises(ValueError):
        z.compress(line(1,-1),points,.1)


matrix = pytest.mark.skipif(not z.build_info["eigen"],reason="requires Eigen")


@matrix
def test_block_chain_and_rotations():
    a = np.array([[1.,1j],[-1j,1.]])
    b = np.ones((2,2))
    s = z.MatrixSpectrum([-1,1],[a,b],[z.MatrixPole(2.,a)])
    d = z.matrix_discretize(s,[-1.,1.])
    for k in (0,1):
        np.testing.assert_allclose(d.moment(k),s.moment(k),atol=2e-14)
    star = z.matrix_star(d)
    c = z.matrix_to_chain(star)
    assert c.hopping[0].shape == (1,2)
    for w in (1j,.1+.1j,-.2):
        for check in (star,star.spectrum(),c,c.spectrum()):
            np.testing.assert_allclose(check(w),d(w),atol=1e-12)
    for k in range(6):
        np.testing.assert_allclose(z.matrix_to_chain(s,3).spectrum().moment(k),s.moment(k),atol=2e-12)
    u = np.array([[1,1j],[1j,1]])/np.sqrt(2)
    rotated = z.MatrixGF(s).project(u).spectrum
    dd = z.matrix_discretize(rotated,[-1.,1.])
    np.testing.assert_allclose(dd(.5j),u.conj().T@d(.5j)@u,atol=4e-14)
    # Particle-hole symmetry survives truncation, independent of block gauge.
    nambu = s+s.particle_hole()
    c = z.matrix_to_chain(z.matrix_discretize(nambu,[-1,0,1])).truncated(2)
    np.testing.assert_allclose(c.spectrum().particle_hole()(.5j),c(.5j),atol=1e-12)
    with pytest.raises(ValueError):
        z.matrix_star(z.MatrixSpectrum(poles=[z.MatrixPole(2.,-a)]))


@matrix
def test_matrix_algebra_and_checks():
    a = np.array([[1,.5j],[-.5j,1.]])
    b = np.diag([1.,2.])
    w = .7j
    x = z.MatrixGF.frequency(2)
    g = (x-a).inverse()
    h = g*(x-b)
    y = np.linalg.inv(w*np.eye(2)-a)
    np.testing.assert_allclose(h.derivative(w),y-y@y@(w*np.eye(2)-b),atol=1e-14)
    np.testing.assert_allclose(h.transpose()(w),h(w).T)
    np.testing.assert_allclose(h.adjoint()(w),h(-w).conj().T)
    np.testing.assert_allclose(h.reflected()(w),h(-w))
    np.testing.assert_allclose(h.schur_complement([1])(w),1/np.linalg.inv(h(w))[1,1])
    np.testing.assert_allclose((a*g*b)(w),a@y@b)
    assert z.matrix_check_causality([w],[y]).status == z.Status.passed
    assert z.matrix_check_causality([w],[np.diag([-1j,.1j])]).status == z.Status.failed
    assert all(p.status == z.Status.passed for p in z.matrix_check_moments([a,b],(-10,10)))
    assert z.matrix_check_samples(g,[w],[y])[0].status == z.Status.passed
    with pytest.raises(ValueError):
        g.project(np.ones((2,1)))


@matrix
def test_diagram_vertex_order():
    a = np.array([[1.,.3j],[-.3j,2.]])
    b = np.array([[2.,.25],[.25,1.]])
    x = z.MatrixSpectrum(poles=[z.MatrixPole(-1.,a)])
    y = z.MatrixSpectrum(poles=[z.MatrixPole(2.,b)])
    v = np.array([[1.,1j,0,0],[1.,0,2.,.5]])
    c = z.matrix_particle_hole(x,y,v,0.)
    np.testing.assert_allclose(c.spectrum.moment(0),v@np.kron(a.T,b)@v.conj().T)
    p = z.matrix_particle_pair(y,y,v,0.)
    np.testing.assert_allclose(p.spectrum.moment(0),v@np.kron(b,b)@v.conj().T)
    g = z.matrix_fermion_boson(y,y,v,0.)
    np.testing.assert_allclose(g.moment(0),p.spectrum.moment(0))
    u = np.hstack([v,2j*v])
    g = z.matrix_second_order(y,y,x,u,0.)
    np.testing.assert_allclose(g.moment(0),u@np.kron(np.kron(b,b),a.T)@u.conj().T)
