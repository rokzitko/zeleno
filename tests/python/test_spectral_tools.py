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


def test_rounded_threshold_detuning():
    # D(0) = -1 + 1/2 + 2w. The last bit of the pole weight decides
    # whether the threshold carries a third of the spectral mass.
    edge = z.Spectrum.from_bands([z.Band([0,1],[1,1],2.)])
    exact = edge+line(.5,.25)
    assert z.embedded_zeros(exact,1.)[0].weight == pytest.approx(1/3)
    refined = z.Spectrum.from_bands([z.Band([0,.5,1],[1,1,1],2.)])
    assert z.embedded_zeros(refined,.5)[0].weight == pytest.approx(.5)
    shifted = edge+line(.5,.25-2**-55)
    with pytest.raises(RuntimeError,match="detuning"):
        z.embedded_zeros(shifted,1.)
    den = z.GF.frequency()-1-z.GF(shifted)
    with pytest.raises(RuntimeError,match="detuning"):
        den.inverse().decompose_adaptive()
    lazy = z.GF.frequency()-1-(z.GF(edge)+z.GF(line(.5,.25-2**-55)))
    for d in (den,den.decompose(),lazy):
        assert d(0) == -2**-54
        assert d(1e-20j) == pytest.approx(-2**-54+3e-20j,abs=1e-31)
    # The binary64 level nearest 1/3 is below the exact inverse moment.
    cubic = z.Spectrum.from_bands([z.Band([0,1],[1,1],3.)])
    with pytest.raises(RuntimeError,match="detuning"):
        z.embedded_zeros(cubic,1/3)
    with mp.workdps(50):
        assert (z.GF.frequency()-1/3-z.GF(cubic))(0) == float(mp.mpf(1)/3-1/3)
    # The slope of the prefactor rounds to -3, but the far endpoint
    # contributes b/3 to the inverse moment on either side of the node.
    b = 2**-55
    ramp = z.Spectrum.from_bands([z.Band([0,1],[3,b],2.)])
    for s, sign in ((ramp,1),(ramp.reflected(),-1)):
        assert (z.GF.frequency()-sign*.5-z.GF(s))(0) == sign*b/3
        with pytest.raises(RuntimeError,match="detuning"):
            z.embedded_zeros(s,sign*.5)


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


def test_pick_disk():
    # For G=M/(z-e+i gamma), F=z-M/G takes the same value e-i gamma
    # at every node. Its half-plane Cayley transform vanishes there;
    # Schwarz's lemma gives the product of Blaschke factors. Map this
    # disk back through G, independently of the Gram matrix calculation.
    z0 = np.array([-.7+.3j, .5j, .4+.2j, 2+1j])
    m, e, gamma = 2.5, -.8, .45
    f = m/(z0-e+1j*gamma)
    for w in [.65+.9j, -.15+.025j, z0[2]+2e-12, z0[0]+1e-9-3e-10j, z0[1]]:
        r = abs((w-z0)/(w-z0.conj())).prod()
        a, b = w-e+1j*gamma, w-e-1j*gamma
        den = abs(a)**2-r*r*abs(b)**2
        center = m*(a-r*r*b).conjugate()/den
        radius = 2*m*gamma*r/den
        for scale in [1., 1e-280, 1e280]:
            d = z.pick_disk(scale*z0,f/scale,scale*w,mass=m)
            assert d.center*scale == pytest.approx(center,rel=5e-14)
            # At a nearly coincident point use the actual floating grid.
            if scale == 1 or r > 1e-8:
                assert d.radius*scale == pytest.approx(radius,rel=5e-14,abs=0.)
            if r == 0:
                assert d.center == f[1]/scale and d.radius == 0


def test_pick_disk_extreme_gaps():
    # Rescale both mass and frequencies, leaving G=1/(z+i) in the
    # original units unchanged. The two-point Blaschke formula gives
    # the same disk even if a raw coordinate difference overflows.
    for scale in [np.ldexp(1.,-1073), 1., 1e308]:
        p = [scale*1j, scale*(-1+1j)]
        d = z.pick_disk(p,[-.5j,-.2-.4j],scale*(1+1j),mass=scale)
        assert d.center == pytest.approx((9-20j)/49,rel=2e-14)
        assert d.radius == pytest.approx(2*np.sqrt(10)/49,rel=2e-14)

    # For G=M/(z+i y) sampled at i y and 2i y, take w=i y+x.
    # Re C ~ M x/(4 y^2) and R ~ |Re C|/3. The normalized displacement
    # x/y can underflow even though both results are representable.
    for y, x in [(1., np.nextafter(0.,1.)), (1e160, -1e-218)]:
        mass = 1e308
        d = z.pick_disk([1j*y,2j*y],[-.5j*(mass/y),-1j*(mass/y/3)],complex(x,y),mass)
        dx = mass*x/y/y/4
        assert d.center.real == pytest.approx(dx,rel=2e-14,abs=0.)
        assert d.radius == pytest.approx(abs(dx)/3,rel=2e-14,abs=0.)


def test_pick_disk_boundary():
    # A non-Lorentzian measure. Test positivity on both sides of the
    # predicted circle by diagonalizing the *augmented* Gram matrix.
    p = np.array([-.7+.3j, .5j, .4+.2j, 2+1j])
    w = -.4+.7j
    def gf(t):
        return .25/(t+.55+.2j)+.75/(t-1+.5j)
    d = z.pick_disk(p,gf(p),w)
    assert abs(gf(w)-d.center) < d.radius
    t = np.r_[p,w]
    for unit in np.exp(.5j*np.arange(12)):
        for sign in (-1,1):
            g = np.r_[gf(p),d.center+unit*(1+sign*1e-5)*d.radius]
            mat = (g.conj()[None,:]-g[:,None])/(t[:,None]-t.conj()[None,:])
            joint = np.block([[np.ones((1,1)),g.conj()[None,:]],[g[:,None],mat]])
            assert sign*np.linalg.eigvalsh(joint)[0] < -1e-11
    for args in [([1j],[],w), ([1j],[0],w), ([1j],[1j],w), ([1j,3j],[-.5j,-.1j],w),
                 ([1j,1j],[-.5j,-.5j],w), ([1j,3j],[-.5j,-.3j],w), ([1j],[-.5j],w,.4),
                 ([0],[-1j],w), ([1j],[np.nan],w), ([],[],np.inf+1j), ([],[],w,0.),
                 ([],[],w,np.inf), ([],[],-1j)]:
        with pytest.raises(ValueError):
            z.pick_disk(*args)


def test_pick_witness():
    # Complex points and unequal uncertainties. Check the direction by
    # an independent Hermitian solve, and attain the bound by changing G.
    w = np.array([-.7+.3j, .5j, .4+.2j, 2+1j])
    g = np.array([.3-.1j, -.4j, .8-.2j, .6-.4j])
    e = np.array([.02,.04,.01,.03])
    def pick(f):
        return (f.conj()[None,:]-f[:,None])/(w[:,None]-w.conj()[None,:])
    p = z.pick_witness(w,g,e)
    assert p.status == z.Status.failed
    h, b = np.array(p.direction), np.array(p.coefficients)
    assert np.linalg.norm(h) == pytest.approx(1.,abs=2e-15)
    assert p.value == pytest.approx(np.linalg.eigvalsh(pick(g))[0],abs=5e-15)
    np.testing.assert_allclose(pick(g)@h,p.value*h,atol=5e-15,rtol=0.)
    for sign in (-1,1):
        f = g+sign*e*b.conj()/abs(b)
        q = np.vdot(h,pick(f)@h)
        assert q == pytest.approx(p.value+sign*p.bound,abs=5e-15)
        assert q == pytest.approx((b@f).real,abs=5e-15)
    # A two-line spectrum lies inside these disks.
    f = .3/(w+.7)+.7/(w-2)
    assert z.pick_witness(w,g,abs(f-g)).status != z.Status.failed
    zero = z.pick_witness(w,np.zeros_like(w))
    assert zero.value == zero.bound == 0 and np.linalg.norm(zero.direction) == 1
    assert z.pick_witness([2j],[2+1j],[.1]).value == -.5
    assert z.pick_witness([1j,1j],[-1j,-1j]).status != z.Status.failed
    for scale in [1e-280,1e280]:
        r = z.pick_witness(scale*w,g,e)
        assert r.value*scale == pytest.approx(p.value,rel=1e-14)
        assert r.bound*scale == pytest.approx(p.bound,rel=1e-14)
    for args in [([],[]),([0.],[1j]),(w,g[:-1]),(w,g,[-1]*4),(w,g,[],np.inf)]:
        with pytest.raises(ValueError):
            z.pick_witness(*args)


def test_pick_witness_underflow():
    # One line of mass 156*t at zero. The exact form has a null direction,
    # but rounding the individual products can give a negative subnormal.
    t = np.nextafter(0.,1.)
    assert z.pick_witness([1j,3j],[-156j*t,-52j*t]).status != z.Status.failed
    # The disk includes the zero measure, even after division by 0.3.
    assert z.pick_witness([.3j],[4j*t],[4*t]).status != z.Status.failed


def test_stieltjes_margins():
    # A shifted vertical line through a positive, asymmetric spectrum.
    h = np.array([.01,.15,.25,.5,1.3,1.7,2.4,6.])
    g = .6/(.4+1j*h)+.4/(-1.1+1j*h)
    findings = z.check_stieltjes(h,g,7)
    assert len(findings) == 15
    assert all(f.status == z.Status.passed for f in findings)
    # The kth signed difference of 1/(x+t) is 1/prod(x_i+t);
    # for x/(x+t) the positive numerator is t at every k >= 1.
    x = h*h
    t = np.array([.4**2,1.1**2])
    for j in (0,1):
        norm = sum(y**(2*j-1)/np.prod(abs(x[x != v]-v)) for y,v in zip(h,x))
        value = np.array([.6,.4])@(t**j/np.prod(x[:,None]+t,axis=0))/norm
        assert findings[-2+j].value == pytest.approx(value,abs=3e-16)
    # The Pick eigenvalue error estimate is inconclusive at .03.
    # A decrease by .2 in the product requires at least .2/4 = .05.
    samples = [-.5j,-.1j]
    for bound,status in [(.03,z.Status.failed),(.05,z.Status.inconclusive)]:
        f = z.check_stieltjes([1,3],samples,errors=[bound]*2)[-1]
        assert f.status == status and f.value == pytest.approx(-.05)
    assert z.check_stieltjes([1],[.1j])[0].status == z.Status.failed
    assert len(z.check_stieltjes(h,g,0)) == 1
    # An uncertain window must not hide a distinct, definite failure.
    f = z.check_stieltjes([1,2,3,4],[-3j,-.1j,-.5j,-.1j],1,[4,0,0,0])[-1]
    assert f.status == z.Status.failed and f.frequency == 3.
    for a,b in [([],[]),([0],[1j]),([np.inf],[1j]),([1],[np.nan]),([1,2],[1j]),([2,1],samples)]:
        with pytest.raises(ValueError):
            z.check_stieltjes(a,b)
    for kw in [dict(atol=-1),dict(errors=[0,-1]),dict(max_order=65)]:
        with pytest.raises(ValueError):
            z.check_stieltjes([1,2],samples,**kw)


def test_stieltjes_scales():
    # Squaring the heights directly would overflow or underflow.
    for scale in [1e-280,1e280]:
        h = scale*np.arange(1.,9.)
        g = -1j/np.arange(1.,9.)
        assert all(f.status == z.Status.passed for f in z.check_stieltjes(h,g,7))
        f = z.check_stieltjes(h[:3],[-.5j,-.3j,-.28j])[-1]
        assert f.value == pytest.approx(-.22/30,abs=2e-16)
    # The relative weight underflows, but its contribution does not.
    f = z.check_stieltjes([1e-210,1e210],[-1e300j,0j])[-1]
    assert f.status == z.Status.failed
    assert f.value == pytest.approx(-1e-120,rel=1e-15,abs=0.)


def test_consistency_matrix_formation():
    # A line at the upper endpoint saturates the support inequality.
    f = z.check_moments([1,1,1],(.2,1))[-1]
    assert f.status == z.Status.inconclusive
    assert z.check_moments([1,1,1+1e-10],(.2,1))[-1].status == z.Status.failed
    # The exact Pick matrix of a single line has rank one. Computing its
    # off-diagonal entry amplifies input roundoff by about 10^6.
    pts = [1e-6j,1e-6+1e-6j]
    g = [1/(w-1) for w in pts]
    assert z.check_causality(pts,g).status != z.Status.failed
    assert z.check_causality(pts,[g[0],g[1]-1e-10]).status == z.Status.failed
    assert z.pick_witness(pts,g).status == z.Status.inconclusive
    assert z.pick_witness(pts,[g[0],g[1]-1e-10]).status == z.Status.failed


@pytest.mark.parametrize("c,d", [(1.e8,1.),(-1.,2**-28)])
def test_displaced_laurent_coefficients(c,d):
    s = line(c-d,.5)+line(c+d,.5)
    bath = z.GF.frequency()-c-z.GF(s).inverse()
    # Delta = d^2/(z-c), including for a width below sqrt(eps)*|c|.
    np.testing.assert_allclose(bath.high_frequency(4)[2:],
                               [d*d*c**j for j in range(4)],rtol=3e-15,atol=0.)
    for w in (0.,.1j,10j*abs(c)):
        assert abs(bath(w)*(w-c)/d**2-1) < 2e-14
        assert abs(bath.derivative(w)*(w-c)**2/d**2+1) < 2e-14


def test_nonunit_displaced_inverse():
    c, mass = 1.e8, 1.3
    # Empty panels and zero-weight poles do not extend the support.
    empty = z.Spectrum([-1,0],[0.,0.],[z.Pole(0,0)])
    g = z.GF(line(c-1,mass/2)+line(c+1,mass/2)+empty)
    bath = (z.GF.frequency()-c)/mass-g.inverse()
    np.testing.assert_allclose(bath.high_frequency(2),[0,0,1/mass,c/mass],rtol=3e-15,atol=0.)
    for w in (0.,.1j,1e9j):
        assert abs(bath(w)*(w-c)*mass-1) < 2e-14
        assert abs(bath.derivative(w)*(w-c)**2*mass+1) < 2e-14


def test_divided_difference_at_a_smooth_knot():
    g = z.GF(z.Spectrum([-1,0,1],[.5]*3))
    for eta in [1e-8,1e-12,1e-17,-1e-17]:
        h = 1j*eta
        assert abs(g.divided_difference(h,2*h)-1.) < 2e-15
        if eta > 0:
            assert abs(g.divided_difference(0,h)-1.) < 2e-15
        # A segment crossing the cut still contains the full jump.
        assert abs(eta*g.divided_difference(h,-h)+np.arctan(1/eta)) < 2e-15
    # Linear density A=1+E: G=(1+z)log((z+1)/(z-1))-2.
    ramp = z.GF(z.Spectrum([-1,0,1],[0.,1.,2.]))
    assert abs(ramp.divided_difference(0,1e-18j)-(2-1j*np.pi)) < 2e-14
    # A true change of slope gives a logarithm, not a finite derivative.
    corner = z.GF(z.Spectrum([-1,0,1],[1.,1.,1.+1j]))
    with mp.workdps(60):
        def exact(x):
            return mp.log(x+1)-mp.log(x-1)+1j*(x*(mp.log(x)-mp.log(x-1))-1)
        h = mp.mpc(0,1e-20)
        ref = complex((exact(2*h)-exact(h))/h)
    assert abs(corner.divided_difference(1e-20j,2e-20j)-ref) < 3e-14


def test_derivative_of_inverse_difference():
    x = z.GF.frequency()
    g = z.GF(line(-1,.5)+line(1,.5))
    for q in (x,x-.125/x):
        bath = q-g(q).inverse() if q is not x else x-g.inverse()
        # Delta(q)=1/q, even when both inverse slopes round to one.
        for w in (3j,2**30*1j):
            assert abs(bath.derivative(w)*q(w)**2+q.derivative(w)) < 1e-14
            assert abs(bath.divided_difference(w,2*w)*q(w)*q(2*w)+q.divided_difference(w,2*w)) < 1e-14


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


@pytest.mark.parametrize("scale", [1.,1e-110,1e110])
def test_compression_extreme_scales(scale):
    # Rescaling E and all line weights together leaves G(i*eta) invariant.
    s = z.Spectrum([-scale,scale],[.25,.25],
                   [z.Pole(sign*.5*scale,.25*scale) for sign in (-1,1)])
    eta = 1e-12 if scale == 1 else .5
    w = 1j*(eta*scale)
    ref = -.5j*(np.arctan(1/eta)+eta/(.25+eta**2))
    c = z.compress(s,[w],.01,preserve_poles=False)
    assert abs(c.spectrum(w)-ref) <= c.bounds[0] <= .01


matrix = pytest.mark.skipif(not z.build_info["eigen"],reason="requires Eigen")


@matrix
def test_displaced_matrix_tail():
    c = 1.e8
    eye = np.eye(2,dtype=complex)
    # Two equal residues per pair. The variance has complex off-diagonal elements.
    a = np.array([[.25,.125j],[-.125j,.25]])
    b = .5*eye-a
    poles = [z.MatrixPole(c+sign*d,m) for d,m in [(1,a),(2,b)] for sign in (-1,1)]
    g = z.MatrixGF(z.MatrixSpectrum(poles=poles))
    bath = z.MatrixGF.frequency(2)-c*eye-g.inverse()
    var = 2*a+8*b
    np.testing.assert_allclose(bath.high_frequency(1)[2],var,rtol=2e-15,atol=0.)
    w = 10j*c
    # The next term is O((w-c)^-3), below roundoff here.
    np.testing.assert_allclose((w-c)*bath(w),var,rtol=2e-14,atol=0.)
    np.testing.assert_allclose(-(w-c)**2*bath.derivative(w),var,rtol=2e-14,atol=0.)
    assert z.matrix_check_moments([eye]*3,(.2,1))[-1].status != z.Status.failed


@matrix
def test_noncommuting_inverse_difference():
    # Independent high-precision inversion; the factors in the derivative
    # cannot be permuted. Even z near zero is far from this narrow band.
    c = 1.e8
    eye = np.eye(2,dtype=complex)
    a = np.array([[.25,.125j],[-.125j,.25]])
    b = np.array([[.5,.0625],[.0625,.25]])
    poles = [(c-2,a),(c+.5,b),(c+1,eye-a-b)]
    m = sum(e*v for e,v in poles)
    g = z.MatrixGF(z.MatrixSpectrum(poles=[z.MatrixPole(e,v) for e,v in poles]))
    bath = z.MatrixGF.frequency(2)-m-g.inverse()
    with mp.workdps(70):
        def exact(w):
            w = mp.mpc(w)
            g, dg = mp.zeros(2), mp.zeros(2)
            for e,v in poles:
                g += mp.matrix(v.tolist())/(w-e)
                dg -= mp.matrix(v.tolist())/(w-e)**2
            inv = g**-1
            return w*mp.eye(2)-mp.matrix(m.tolist())-inv, mp.eye(2)+inv*dg*inv
        for w in (3+5j,1e9j):
            ref, slope = exact(w)
            dd = (ref-exact(2*w)[0])/(-w)
            for actual, expected in [(bath(w),ref),(bath.derivative(w),slope),(bath.divided_difference(w,2*w),dd)]:
                np.testing.assert_allclose(actual,np.array(expected.tolist(),complex),rtol=3e-14,atol=0.)


@matrix
@pytest.mark.parametrize("shells", [65,100])
@pytest.mark.parametrize("mixed", [False,True])
def test_block_chain_lowest_scale(shells,mixed):
    a = b = .5*np.eye(2,dtype=complex)
    if mixed:
        a = np.array([[.4,.15j],[-.15j,.6]])
        b = np.array([[.55,.12],[.12,.45]])
    s = z.matrix_discretize(z.MatrixSpectrum([-1,1],[a,b]),z.logarithmic_grid(1,2,shells))
    chain = z.matrix_to_chain(s)
    reconstructed = chain.spectrum()
    for w in (1j*2.**(-shells-1),.2j):
        ref = s(w)
        # Only the response is invariant under rotations of degenerate orbitals.
        for value in (chain(w),reconstructed(w)):
            assert np.linalg.norm(value-ref) < 2e-12*np.linalg.norm(ref)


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
