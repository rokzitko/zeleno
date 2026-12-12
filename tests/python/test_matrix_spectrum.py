"""Matrix spectral measures and zeros of the projected resolvent."""
import numpy as np
import pytest
import zeleno as z


pytestmark = pytest.mark.skipif(not hasattr(z, "matrix_dyson"), reason="requires Eigen")


def rotate(a, u):
    return u@a@u.conj().T


def test_shared_auxiliary_level_with_noncommuting_residues():
    # Project out two degenerate auxiliaries, then identify the first as
    # the self-energy and the second as the bath, independently of basis.
    v = np.array([[.4,.1j],[.2j,.5]])
    h = np.block([[np.diag([.1,-.2]),v],[v.conj().T,np.zeros((2,2))]])
    e,u = np.linalg.eigh(h)
    s = z.MatrixSpectrum(poles=[z.MatrixPole(x,np.outer(c,c.conj())) for x,c in zip(e,u[:2].T)])
    inv = z.matrix_bath_poles(s,(-.1,.1))
    sigma = z.MatrixPole(0,v[:,:1]@v[:,:1].conj().T)
    r, = z.separate_matrix_bath_poles(inv,[sigma],1e-14)
    assert r.status == z.PoleStatus.resolved
    np.testing.assert_allclose(r.bath.weight,v[:,1:]@v[:,1:].conj().T,rtol=0,atol=2e-15)
    np.testing.assert_allclose(r.difference,r.inverse.weight-r.self_energy.weight,rtol=0,atol=1e-16)
    assert z.separate_matrix_bath_poles(inv,inv)[0].status == z.PoleStatus.cancelled
    p = z.MatrixPole(0,np.eye(2))
    for b in (np.eye(3), np.diag([1,-.1]), np.array([[1,.1j],[.1j,1]])):
        with pytest.raises(ValueError):
            z.separate_matrix_bath_poles([p],[z.MatrixPole(0,b)])
    for delta,status in [(1e-9,z.PoleStatus.inconsistent),(1e-11,z.PoleStatus.unresolved)]:
        b = z.MatrixPole(0,np.diag([1+delta,.5]))
        r, = z.separate_matrix_bath_poles([p],[b],resolution=1e-10)
        assert r.bath is None and r.status == status


def test_complex_spectrum_and_thermal_conventions():
    # A linearly varying orbital polarization plus a bound state.
    unit = np.eye(2)
    a = np.array([[.4, .1j], [-.1j, .1]])
    b = .5*unit-a
    c = .5*unit
    s = z.MatrixSpectrum([-1,1], [a,b], [z.MatrixPole(2,c)])
    assert s.dimension == 2 and list(s.grid) == [-1.,1.]
    np.testing.assert_array_equal(s.density[1], b)
    np.testing.assert_array_equal(s.poles[0].weight, c)
    samples, poles = s.density, s.poles
    samples[0][0,0] = 4
    poles[0].weight[0,0] = 5
    np.testing.assert_array_equal(s.density[0], a)
    np.testing.assert_array_equal(s.poles[0].weight, c)
    np.testing.assert_array_equal(s.continuum(3.), np.zeros((2,2)))
    np.testing.assert_array_equal(s.continuum(-1.), a)
    np.testing.assert_allclose(s.moment(0), unit, atol=1e-15, rtol=0)
    np.testing.assert_allclose(s.moment(1), (b-a)/3+2*c, atol=1e-15, rtol=0)
    np.testing.assert_allclose(s.moment_about(2,2), 13*(a+b)/3-4*(b-a)/3, atol=2e-15, rtol=0)
    for w in (-.6+.3j, .7-.2j):
        log = np.log(w+1)-np.log(w-1)
        expected = ((a+b)*log+(b-a)*(w*log-2))/2+c/(w-2)
        np.testing.assert_allclose(s(w), expected, atol=1e-15, rtol=0)
        np.testing.assert_allclose(s(w.conjugate()), s(w).conj().T, atol=1e-15, rtol=0)
        assert abs(s.element(0,1)(w)-expected[0,1]) < 1e-15
    np.testing.assert_allclose(z.damping(s(.3))/np.pi, .35*a+.65*b, atol=1e-15, rtol=0)
    np.testing.assert_allclose(s.occupation(0), .75*a+.25*b, atol=1e-15, rtol=0)
    np.testing.assert_allclose(s.imaginary_time(7,7), -s.occupation(1/7), atol=1e-14, rtol=0)
    np.testing.assert_allclose(s.imaginary_time(0,7)+s.imaginary_time(7,7), -unit, atol=1e-14, rtol=0)
    with pytest.raises(ValueError):
        s(2)
    with pytest.raises(ValueError):
        s.element(-1,0)


def projected_resolvent(h, levels, v):
    # Diagonalize the entire system. Retain the impurity components
    # only, without using the Schur complement or its singularities.
    total = np.block([[h, v], [v.conj().T, np.diag(levels)]])
    e, states = np.linalg.eigh(total)
    return z.MatrixSpectrum(poles=[z.MatrixPole(x, np.outer(u,u.conj()))
                                   for x, u in zip(e, states[:len(h)].T)])


def test_noncommuting_star_and_degenerate_bath():
    h = np.array([[-.31, .1+.17j], [.1-.17j, .4]])
    v = np.array([[.3, .12j, -.17, .23j], [.2j, .25, -.19j, -.33]])
    levels = np.array([-.8, .17, .17, 1.3])
    # The repeated level contributes one rank-two residue. A determinant
    # sign test would miss it. Compare in unrelated complex orbital bases.
    u = np.array([[1, 1j], [1j, 1]])/np.sqrt(2)
    for basis in (np.eye(2), u):
        local = rotate(h,basis)
        s = projected_resolvent(local,levels,basis@v)
        np.testing.assert_allclose(s.moment(1), local, rtol=0, atol=3e-15)
        poles = z.matrix_bath_poles(s)
        assert len(poles) == 3
        # Reference data inherit the error of diagonalizing a 6x6 matrix.
        for pole, energy in zip(poles, np.unique(levels)):
            coupling = basis@v[:,levels == energy]
            assert abs(pole.energy-energy) < 3e-15
            np.testing.assert_allclose(pole.weight, coupling@coupling.conj().T, atol=5e-15, rtol=0)
        central, = z.matrix_bath_poles(s, gap=(0., .2))
        assert np.linalg.matrix_rank(central.weight, tol=1e-13) == 2
        bath = z.MatrixSpectrum(poles=poles)
        np.testing.assert_allclose(bath.moment(0), s.moment(2)-local@local, atol=5e-15, rtol=0)
        for w in (-1+.1j, .17+.02j, -.5j):
            expected = (v/(w-levels))@v.conj().T
            np.testing.assert_allclose(bath(w), rotate(expected,basis), atol=2e-13, rtol=0)


def test_partial_null_space_and_rank_deficient_edges():
    # Two orbitals have the same zero, the third has none. The null-space
    # derivative is not proportional to the identity.
    rng = np.random.default_rng(20261212)
    u, _ = np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))
    weights = [(-2,[0,.5,0]), (-1,[.5,0,0]), (1,[.5,0,0]), (2,[0,.5,0]), (3,[0,0,1])]
    s = z.MatrixSpectrum(poles=[z.MatrixPole(x,rotate(np.diag(a),u)) for x,a in weights])
    pole, = z.matrix_bath_poles(s)
    assert abs(pole.energy) < 1e-15
    np.testing.assert_allclose(pole.weight, rotate(np.diag([1.,4.,0.]),u), rtol=0, atol=1e-14)
    np.testing.assert_allclose(s(pole.energy)@pole.weight, 0., rtol=0, atol=2e-15)


def test_nearby_spectator_pole_does_not_change_the_residue():
    # One rotated channel has G=x/(x^2-1/4); the orthogonal one has a
    # pole close to zero. Forming the full derivative first would put
    # terms of order 10^12 into a projection whose exact answer is four.
    v = np.array([.6,.8j])
    proj = np.outer(v,v.conj())
    s = z.MatrixSpectrum(poles=[z.MatrixPole(-.5,proj/2), z.MatrixPole(.5,proj/2),
                                z.MatrixPole(1e-6,np.eye(2)-proj)])
    pole, = z.matrix_bath_poles(s)
    assert abs(pole.energy) < 1e-14
    np.testing.assert_allclose(pole.weight, proj/4, atol=1e-14, rtol=0)


def test_nearby_level_with_a_rotating_zero_mode():
    # Mixing makes the null vector energy dependent. The nearest local
    # level is 8.4e-6 from the bath pole, amplifying eigenvector roundoff.
    u = np.array([[.6,.8j],[.8j,.6]])
    v = .5*u[:,:1]
    h = rotate(np.array([[.15,.22j],[-.22j,1e-5]]),u)
    pole, = z.matrix_bath_poles(projected_resolvent(h,[0.],v))
    assert abs(pole.energy) < 3e-15
    np.testing.assert_allclose(pole.weight, v@v.conj().T, atol=2e-11, rtol=0)


def test_spectator_does_not_merge_two_resolved_crossings():
    # The third channel dominates the norm of G by six orders of magnitude.
    # Both crossings are well resolved in the first two channels.
    p = .5-5e-10
    s = z.MatrixSpectrum(poles=[z.MatrixPole(-1,np.diag([p,1-p,0.])),
                                z.MatrixPole(1,np.diag([1-p,p,0.])),
                                z.MatrixPole(1e-6,np.diag([0.,0.,1.]))])
    lo, hi = z.matrix_bath_poles(s)
    assert abs(lo.energy+1e-9) < 3e-16
    assert abs(hi.energy-1e-9) < 3e-16
    np.testing.assert_allclose(lo.weight, np.diag([1.,0.,0.]), atol=1e-15, rtol=0)
    np.testing.assert_allclose(hi.weight, np.diag([0.,1.,0.]), atol=1e-15, rtol=0)


def test_mixed_continuum_covariance_and_scalar_reduction():
    # A hard edge in one channel need not diverge in the other.
    u = np.array([[1.,-1j],[-1j,1.]])/np.sqrt(2)
    a = rotate(np.diag([.25,0.]),u)
    b = rotate(np.diag([.75,.25]),u)
    c = rotate(np.diag([0.,.75]),u)
    s = z.MatrixSpectrum([-2,-1],[a,a],[z.MatrixPole(.5,b),z.MatrixPole(2,c)])
    first, second = z.matrix_bath_poles(s)
    ref, = z.bath_poles(z.Spectrum([-2,-1],[.25,.25],[z.Pole(.5,.75)]))
    assert abs(first.energy-ref.energy) < 2e-15
    np.testing.assert_allclose(first.weight, rotate(np.diag([ref.weight,0]),u), rtol=0, atol=3e-15)
    assert abs(second.energy-.875) < 1e-15
    np.testing.assert_allclose(second.weight, rotate(np.diag([0.,.25*.75*1.5**2]),u), rtol=0, atol=3e-15)
    for center, p in ((0.,.1), (1e8,1e-7)):
        one = z.MatrixSpectrum(poles=[z.MatrixPole(center-1,np.array([[p]])),
                                      z.MatrixPole(center+1,np.array([[1-p]]))])
        pole, = z.matrix_bath_poles(one)
        assert pole.energy == (center-1)+2*p
        assert abs(pole.weight[0,0]/(4*p*(1-p))-1) < 2e-15


def test_normalization_and_split_zeros():
    # Apply a positive nonunitary congruence to the two scalar channels.
    # Symmetric normalization must undo it even for nondiagonal M0.
    a = np.diag([.5-.000001, .5+.000001])
    b = np.array([[.98, .02j], [-.02j, 1.03]])
    s = z.MatrixSpectrum(poles=[z.MatrixPole(-1,rotate(a,b)),z.MatrixPole(1,rotate(np.eye(2)-a,b))])
    with pytest.raises(ValueError, match="unit mass"):
        z.matrix_bath_poles(s)
    poles = z.matrix_bath_poles(s, normalization_tolerance=.1)
    assert len(poles) == 2
    for j, pole in enumerate(poles):
        assert abs(pole.energy-(2*a[j,j]-1)) < 1e-15
        # The eigenvector error scales inversely with the small splitting.
        expected = np.diag(np.eye(2)[j])*4*a[j,j]*(1-a[j,j])
        np.testing.assert_allclose(pole.weight, expected, rtol=0, atol=2e-10)


def test_matrix_support_and_invalid_measures():
    unit = np.eye(2)
    with pytest.raises(ValueError):
        z.MatrixSpectrum()
    with pytest.raises(ValueError):
        z.MatrixSpectrum([-1.,1.], [unit])
    with pytest.raises(ValueError):
        z.MatrixSpectrum(poles=[z.MatrixPole(np.inf,unit)])
    with pytest.raises(ValueError):
        z.MatrixSpectrum(poles=[z.MatrixPole(0,unit),z.MatrixPole(1,np.eye(3))])
    for a in (np.array([[.5,.1],[0.,.5]]), np.array([[.5,.6],[.6,.5]])):
        s = z.MatrixSpectrum(poles=[z.MatrixPole(-1,a),z.MatrixPole(1,unit-a)])
        with pytest.raises(ValueError):
            z.matrix_bath_poles(s)
    s = z.MatrixSpectrum([-1.,1.],[unit/2,unit/2])
    assert not z.matrix_bath_poles(s)
    with pytest.raises(ValueError):
        z.matrix_bath_poles(s, gap=(-.1,.1))
    with pytest.raises(ValueError):
        z.matrix_bath_poles(s, normalization_tolerance=np.nan)
    # A zero at a continuum threshold is not an isolated coincidence.
    edge = z.MatrixSpectrum([-1.,0.], [unit/2,unit*0], [z.MatrixPole(1.5,unit*.75)])
    with pytest.raises(RuntimeError, match="gap boundary"):
        z.matrix_bath_poles(edge)
    # Even a discrete line at that edge cannot justify a Laurent expansion.
    a = np.diag([1.,0.])
    edge = z.MatrixSpectrum([-1.,0.], [a/2,a*0], [z.MatrixPole(0,unit-a),z.MatrixPole(1.5,a*.75)])
    with pytest.raises(RuntimeError, match="gap boundary"):
        z.matrix_bath_poles(edge)


def test_coincident_level_and_zero_at_an_open_interval_endpoint():
    a = np.diag([.5,0.])
    collision = z.MatrixSpectrum(poles=[z.MatrixPole(-1,a),z.MatrixPole(0,np.eye(2)-2*a),z.MatrixPole(1,a)])
    pole, = z.matrix_bath_poles(collision)
    assert pole.energy == 0.
    np.testing.assert_array_equal(pole.weight, 2*a)
    assert not z.matrix_bath_poles(collision, gap=(-1.,0.))
    assert not z.matrix_bath_poles(collision, gap=(0.,1.))
    with pytest.raises(ValueError, match="inside the gap"):
        z.matrix_bath_poles(collision, gap=(-.1,.1))


def test_coincident_level_requires_the_mixing_term():
    # Bath at zero coupled only to orbital 0. Orbital 1 is also at
    # zero but mixed with 0. The whole system has levels -0.5, 0, 0.5.
    h = np.array([[0,.3j],[-.3j,0]])
    v = np.array([[.4],[0.]])
    for u in (np.eye(2), np.array([[.6,.8j],[.8j,.6]])):
        s = projected_resolvent(rotate(h,u), [0.], u@v)
        pole, = z.matrix_bath_poles(s)
        assert abs(pole.energy) < 1e-15
        # Ignoring the finite off-diagonal part of G would give .25 instead of .16.
        np.testing.assert_allclose(pole.weight, rotate(v@v.conj().T,u), atol=2e-15, rtol=0)


def test_spectator_does_not_pin_a_resolved_zero_to_a_local_level():
    # Large finite terms at x=0 in the second channel are orthogonal
    # to the first. Its zero is displaced from the local level at x=0.
    p = .5+5e-10
    s = z.MatrixSpectrum(poles=[z.MatrixPole(-1,np.diag([p,0.])),
                                z.MatrixPole(1,np.diag([1-p,0.])),
                                z.MatrixPole(0,np.diag([0.,.5])),
                                z.MatrixPole(-1e-6,np.diag([0.,.5]))])
    lo, hi = z.matrix_bath_poles(s)
    assert abs(lo.energy+5e-7) < 1e-20
    assert abs(hi.energy-1e-9) < 3e-16
    np.testing.assert_allclose(hi.weight, np.diag([1.,0.]), atol=1e-15, rtol=0)


def test_rotated_zero_near_a_coincidence():
    # At the second zero G has eigenvalues of order 1/delta, delta
    # and zero. The residue must select the correct rotated channel.
    rng = np.random.default_rng(42)
    u, _ = np.linalg.qr(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))
    delta = 1e-6
    p = .5+delta/2
    lines = [(-1,[.5,p,0.]), (0,[0.,0.,1.]), (1,[.5,1-p,0.])]
    s = z.MatrixSpectrum(poles=[z.MatrixPole(e,rotate(np.diag(w),u)) for e,w in lines])
    first, second = z.matrix_bath_poles(s)
    assert first.energy == 0.
    assert abs(second.energy-delta) < 2e-15
    # The uncertainty of the eigenspaces scales as epsilon/delta.
    np.testing.assert_allclose(first.weight, rotate(np.diag([1.,0.,0.]),u), rtol=0, atol=1e-9)
    expected = rotate(np.diag([0.,1-delta**2,0.]),u)
    np.testing.assert_allclose(second.weight, expected, rtol=0, atol=1e-9)
    isolated, = z.matrix_bath_poles(s, gap=(delta/2,1.))
    np.testing.assert_allclose(isolated.weight, expected, rtol=0, atol=1e-9)


def test_degenerate_collision_among_other_gap_poles():
    # Two independent divergent modes with unequal residues, plus a
    # two-dimensional zero. Split the central weight over two records.
    a = np.diag([0.,0.,.6,.36])
    x = np.array([[.2,.1j],[-.15j,.3+.2j]])
    h = np.block([[np.zeros((2,2)), x], [x.conj().T, np.zeros((2,2))]])
    unit = np.eye(4)
    rng = np.random.default_rng(591)
    u, _ = np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))
    terms = [(1,(unit-a+h)/2), (0,.25*a), (-1,(unit-a-h)/2), (0,.75*a)]
    s = z.MatrixSpectrum(poles=[z.MatrixPole(e,rotate(w,u)) for e,w in terms])
    poles = z.matrix_bath_poles(s)
    assert len(poles) == 5 and poles[2].energy == 0.
    assert sum(np.linalg.matrix_rank(p.weight, tol=1e-13) for p in poles) == 6
    # Reconstruct the bath on the imaginary axis directly from the
    # supplied G. This tests all positions and residues jointly.
    bath = z.MatrixSpectrum(poles=poles)
    np.testing.assert_allclose(bath.moment(0), rotate(unit-a-h@h,u), rtol=0, atol=1e-14)
    for w in (.1j, .7j, 1+.3j):
        ref = w*unit-s.moment(1)-np.linalg.inv(s(w))
        np.testing.assert_allclose(bath(w), ref, rtol=0, atol=1e-13)


def test_collision_in_a_continuum_gap():
    # Two triangular bands and an atom at x=0. Only the regular part
    # contributes to D00 and to B01 in the Laurent expansion.
    q = .2j
    a = np.array([[1.,q],[q.conjugate(),.25]])
    s = z.MatrixSpectrum([-2,-1,1,2], [a.conj(),a*0,a*0,a], [z.MatrixPole(0,np.diag([0.,.75]))])
    pole, = z.matrix_bath_poles(s)
    expected = 1/(2*np.log(2)-1+abs(2*q*(1-np.log(2)))**2/.75)
    assert pole.energy == 0.
    np.testing.assert_allclose(pole.weight, np.diag([expected,0.]), rtol=0, atol=4e-15)
