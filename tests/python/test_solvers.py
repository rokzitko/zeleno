"""Independent limits of the operations used by impurity solvers."""
import numpy as np
import pytest

import zeleno as z


def lines(*levels):
    return z.Spectrum(poles=[z.Pole(e,w) for e,w in levels])


def test_nonanalytic_kernel_and_atom_at_cut():
    # A power times a squared log has integral 2/(p+1)^3. Each side
    # approaches the same cut, whose value belongs to the atom alone.
    left = z.Spectrum.from_bands([z.Band([0,1],[1,1],0,-.75,right_log=2)])
    s = left + left.reflected().shifted(2) + lines((1,2+3j))
    k = lambda x: 1j if x < 1 else (2 if x > 1 else -1)
    assert s.integrate(k,cuts=[1]) == pytest.approx(254+125j,abs=3e-13)
    a = z.Spectrum([0,1],[1,1])
    c = .317
    value = a.integrate(lambda x: np.sqrt(abs(x-c)),cuts=[c],atol=1e-12)
    assert value == pytest.approx(2/3*(c**1.5+(1-c)**1.5),abs=1e-12)
    gapped = z.Spectrum([-2,-1,1,2],[1,0,0,1])
    assert gapped.integrate(lambda x: 1/x) == pytest.approx(0,abs=1e-14)


def test_spectral_kernels_and_low_temperature():
    # A normalized power law on 0..1, plus a complex zero mode.
    s = z.Spectrum.from_bands([z.Band([0,1],[.5,.5],-.5)], [z.Pole(0,2j)])
    assert s.integrate(lambda x: 1j*x**3+1) == pytest.approx(1+15j/7, abs=1e-14)
    assert s.integrate(lambda x: float(x < .25),cuts=[.25]) == pytest.approx(.5+2j, abs=1e-14)
    t = s.reweight(lambda x: 1-2j*x)
    assert t.moment(0) == pytest.approx(1+4j/3, abs=1e-14)
    assert t.continuum(.01) == pytest.approx(5-.1j)
    l,r = s.thermal_split(0)
    assert l.moment(0) == 1j and r.moment(0) == pytest.approx(1+1j)
    cold = z.Spectrum([-1,1],[.5,.5])
    a,b = cold.thermal_split(1e-6,atol=1e-10,rtol=1e-6)
    assert a.weight(0,1).real == pytest.approx(.5e-6*np.log(2),rel=2e-6)
    assert b.weight(-1,0) == pytest.approx(a.weight(0,1),abs=2e-15)
    assert z.Spectrum().integrate(lambda x: np.nan) == 0
    with pytest.raises(ValueError):
        cold.thermal_split(-.5)
    with pytest.raises(RuntimeError):
        s.reweight(np.exp,max_points=2)


def test_interpolation_gaps_windows_and_compression():
    s = z.Spectrum([-2,-1,0,1,2],[0,1,0,0,1],interpolation=z.Interpolation.steffen)
    t = s.restrict(-1.75,1.9)
    x = np.linspace(-1.75,1.9,113)
    q = t.refine(atol=1e-7,rtol=0).simplify(atol=2e-7,rtol=0)
    assert q.gaps() == [(0.,1.)]
    np.testing.assert_allclose([q.continuum(e) for e in x],[s.continuum(e) for e in x],atol=3e-7,rtol=0)
    assert t.regrid([-2,-1,2]).gaps() == [(0.,1.)]
    with pytest.raises(ValueError):
        s.regrid([-2,2])
    p = lines((1e8,.25),(1e8+.5,.75),(1e8+1,.5))
    u = p.compress_poles(.5)
    assert [l.energy for l in u.poles] == [1e8+.375,1e8+1]
    assert z.moment_distance(u,p,2,origin=1e8) == 0
    with pytest.raises(ValueError):
        lines((0,-1)).compress_poles(1.)


def test_lehmann_ensemble_and_small_transition():
    op = np.array([[0,1j,1],[2,0,0],[0,0,0]],complex)
    e = [5.,5.,8.]
    r = z.lehmann(e,op,np.inf,z.Statistics.boson)
    assert r.static_weight == 2.5
    assert r.spectrum.moment(0) == .5
    assert r.spectrum.boson_time(0,100,r.static_weight) == -3.
    g = z.lehmann(e,op,1j*op,1e6)
    assert g.spectrum.moment(0) == -5.5j
    assert g.spectrum.pole_weight(0,.1) == -5j
    c = [[0,1],[0,0]]
    b = z.lehmann([0,1e-18],c,1.,z.Statistics.boson)
    assert b.spectrum.poles[0].weight.real == pytest.approx(.5e-18,rel=1e-15,abs=0)
    for bad in ([], [1,2,3], [1,np.nan]):
        with pytest.raises(ValueError):
            z.lehmann(bad,c,1)


@pytest.mark.skipif(not z.build_info["eigen"],reason="requires Eigen")
def test_operator_matrix_and_adaptive_orbital_inverse():
    c = np.array([[0.,1.],[0.,0.]])
    b = z.matrix_lehmann([0.,1.],[c,2j*c],4)
    w = np.array([[1,-2j],[2j,4]])
    np.testing.assert_allclose(b.spectrum.integrate(lambda x: x+1j),w*(1+1j))
    s = z.MatrixSpectrum([-1,1],[.5*np.eye(2)]*2)
    inv = z.MatrixGF(s).inverse().decompose_adaptive()
    np.testing.assert_allclose(inv(.7j),1j*np.eye(2)/np.arctan(1/.7),atol=1e-5)
    shifted = z.MatrixGF(s.shifted(1e8)).inverse().decompose_adaptive()
    np.testing.assert_allclose(shifted.spectrum.moment(0),-np.eye(2)/3,atol=2e-6,rtol=0)


@pytest.mark.parametrize("beta",[.5,12.,100.])
def test_matsubara_occupation_and_lindhard_function(beta):
    e,f = -.25,.6
    a,b = [z.GF(lines((v,1.))) for v in (e,f)]
    n,m = [1/(1+np.exp(beta*v)) for v in (e,f)]
    iw = a.to_iw(128,beta)
    moments = [e**k for k in range(16)]
    for val in (z.matsubara_sum(a,beta,moments=16), z.matsubara_sum(iw,moments),
                z.matsubara_sum(iw.values,beta,moments)):
        assert val == pytest.approx(n,abs=3e-15)
    assert z.matsubara_sum_product(a,b,beta,moments=16) == pytest.approx((n-m)/(e-f),abs=3e-15)
    for j in (-2,0,1):
        ref = (m-n)/(e-f+2j*np.pi*j/beta)
        assert z.bubble(a,b,beta,j,moments=16) == pytest.approx(ref,abs=4e-15)
    assert z.matsubara_sum_product(a,z.GF(2.),beta,moments=16) == pytest.approx(2*n,abs=6e-15)
    assert z.matsubara_sum(b,beta,moments=16,statistics=z.Statistics.boson) == pytest.approx(
        -1/np.expm1(beta*f),abs=4e-15)
    with pytest.raises(ValueError):
        z.matsubara_sum(z.GF(1.),beta)


def test_discrete_and_continuous_convolution():
    # Uniform bands on disjoint intervals plus a complex isolated line.
    s = z.Spectrum.from_bands([z.Band([0,1],[1,1]),z.Band([4,5],[2,2])],[z.Pole(-2,1j)])
    t = z.convolve(s,s)
    assert t.continuum_gaps() == [(-1.,0.),(3.,4.),(6.,8.)]
    assert t.continuum(-1.5) == 2j
    assert t.continuum(5.) == pytest.approx(4.)
    assert t.poles[0].energy == -4 and t.poles[0].weight == -1
    for k in range(4):
        w = (1,3,3,1) if k == 3 else ((1,), (1,1), (1,2,1))[k]
        ref = sum(c*s.moment(j)*s.moment(k-j) for j,c in enumerate(w))
        assert t.moment(k) == pytest.approx(ref,rel=3e-15)
    ramp = z.Spectrum([0,1],[0,2])
    h = z.convolve(ramp,ramp,atol=1e-10,rtol=1e-6)
    assert h.continuum(.3).real == pytest.approx(2*.3**3/3,rel=2e-6)
    assert h.moment(0).real == pytest.approx(1.,rel=1e-6)
    assert not z.convolve(z.Spectrum(),t).support()


def test_coincident_thresholds():
    s = z.Spectrum.from_bands([z.Band([0,1],[.5,.5],-.5)])
    t = z.convolve(s,s.reflected())
    # Integral from x to 1 of 1/(4 sqrt(e(e-x))).
    for x in (.01,.27,.87):
        for w in (x,-x):
            assert t.continuum(w).real == pytest.approx(.5*np.arccosh(1/np.sqrt(x)),rel=2e-5)
    assert t.moment(0).real == pytest.approx(1.,rel=1e-5)
    with pytest.raises(ValueError):
        t.continuum(0.)
    # Both opposite corners now produce the same interior singularity.
    a = z.Spectrum.from_bands([z.Band([-1,1],[1.,1.],-.9,-.9)])
    a = (1/a.moment(0))*a
    assert z.convolve(a,a).moment(0) == pytest.approx(1.,rel=1e-5)
    # Finite steps B(1/2,1/2) coexist with a logarithm at the center.
    arc = z.Spectrum.from_bands([z.Band([0,1],[1.,1.],-.5,-.5)])
    pair = z.convolve(arc,arc)
    for edge in (0.,2.):
        assert pair.continuum(edge) == pytest.approx(np.pi,abs=3e-15)


def test_distances_and_adaptive_inverse():
    s = z.Spectrum([-1,1],[.5,.5])
    assert z.wasserstein_distance(s,lines((0.,1.))) == pytest.approx(.5,abs=2e-14)
    assert z.wasserstein_distance(s,s.shifted(.137)) == pytest.approx(.137,abs=2e-14)
    assert z.wasserstein_distance(lines((1,1)),lines((1+2**-38,1))) == 2**-38
    with pytest.raises(ValueError):
        z.wasserstein_distance(lines((1,2)),s)
    # A weakly coupled box has exterior states exponentially close to
    # its jumps, unresolvable in double precision even with refinement.
    with pytest.raises(RuntimeError,match="pole unresolved"):
        (z.GF.frequency()-.31-1e-3*z.GF(s)).inverse().decompose_adaptive()
    bath = z.Spectrum([-1,0,1],[0.,1.,0.])
    g = (z.GF.frequency()-.31-1e-3*z.GF(bath)).inverse()
    x = g.decompose_adaptive([.25,.31,.4],1e-8,1e-5)
    assert z.gf_distance(x,g,[1j,.31+.1j]) < 5e-5
    with pytest.raises(RuntimeError):
        g.decompose_adaptive(max_points=3)
    # The resonance is in the last seed interval, narrower than 1e-11.
    narrow = (z.GF.frequency()-.92-1e-11*z.GF(bath)).inverse()
    assert narrow.decompose_adaptive().spectrum.moment(0) == pytest.approx(1.,rel=1e-5)
    inv = z.GF(s+s.shifted(1)).inverse()
    result = inv.decompose_adaptive()
    assert result.spectrum.continuum(0) == 0
    assert z.gf_distance(inv,result,[.1j,1+.2j]) < 1e-5
    assert z.moment_distance(lines((1e100,1)),lines((0.,1)),8,scale=1e100) == 1.


def test_positive_gaussian_rule_and_chain():
    flat = z.Spectrum([-1,1],[.5,.5])
    c = z.to_chain(flat,16)
    k = np.arange(1,16)
    np.testing.assert_allclose(c.onsite,0.,atol=4e-15)
    np.testing.assert_allclose(c.hopping,k/np.sqrt(4*k*k-1),rtol=2e-14)
    p = c.truncated(6).spectrum()
    x,w = np.polynomial.legendre.leggauss(6)
    np.testing.assert_allclose([v.energy for v in p.poles],x,atol=2e-15)
    np.testing.assert_allclose([v.weight for v in p.poles],w/2,atol=2e-15)
    chain = z.Spectrum.from_bands([z.Band([-1,1],[1/np.pi]*2,-.5,-.5)])
    rule = z.gauss_quadrature(chain,12)
    np.testing.assert_allclose([v.weight for v in rule.poles],1/12,atol=3e-15,rtol=0)
    grid = z.logarithmic_grid(1.,2.,3)
    star = z.discretize(flat+lines((0,3)),grid)
    assert len(star.poles) == 9
    assert star.moment(0) == 4 and star.moment(1) == 0
    for bad in (z.Spectrum(),lines((0,-1)),lines((1,1j))):
        with pytest.raises(ValueError):
            z.to_chain(bad)


def test_chain_unequal_residues_and_close_levels():
    s = lines((-.4,.3),(0,1e-10),(.1,.45),(.1+1e-9,.05),(.5,.2))
    c = z.to_chain(s)
    assert len(c.onsite) == 5
    for w in (.1j,.1+1e-4j,-.1+1j):
        assert c(w) == pytest.approx(s(w),rel=2e-12)
    ref = np.linalg.eigvalsh(np.diag(c.onsite)+np.diag(c.hopping,1)+np.diag(c.hopping,-1))
    np.testing.assert_allclose([p.energy for p in c.spectrum().poles],ref,rtol=0,atol=3e-15)


def test_logarithmic_chain_lowest_scale():
    # The innermost shell lies well below machine epsilon times the bandwidth.
    grid = z.logarithmic_grid(1,2,65)
    s = z.discretize(z.Spectrum([-1,1],[.4,.6]),grid)
    c = z.to_chain(s)
    iw = 1j*grid[len(grid)//2+1]
    assert c(iw) == pytest.approx(s(iw),rel=2e-12)
    assert c.spectrum()(iw) == pytest.approx(s(iw),rel=2e-12)
