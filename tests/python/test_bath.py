"""Isolated scalar bath poles, including the derivative at a Green function zero."""
import mpmath as mp
import numpy as np
import pytest
import zeleno as z


def dimer(p, center=0.):
    return z.Spectrum(poles=[z.Pole(center-1, p), z.Pole(center+1, 1-p)])


def test_mott_zero_and_partial_cancellation():
    # G_k = 1/(z-e_k-.09/z). Averaging the resolvents leaves G ~ -z/.09.
    h = np.array([[[e,.3],[.3,0.]] for e in (-.6,-.1,.1,.6)])
    e,u = np.linalg.eigh(h)
    s = z.Spectrum(poles=[z.Pole(x,v*v/4) for x,v in zip(e.flat,u[:,0,:].flat)])
    p = z.bath_pole(s,-.1,.1)
    assert abs(p.weight-.09) < 1e-15
    r, = z.separate_bath_poles([p],[z.Pole(0,.09)],energy_tolerance=1e-14)
    assert r.status == z.PoleStatus.cancelled and r.bath is None
    assert r.difference == p.weight.real-.09
    p, = z.bath_poles(dimer(.5))
    for w,status in [(.75,"resolved"), (1+1e-10,"unresolved"), (1-1e-10,"unresolved"), (1.1,"inconsistent")]:
        r, = z.separate_bath_poles([p],[z.Pole(0,w)],resolution=1e-9)
        assert r.status == getattr(z.PoleStatus,status)
        if status == "resolved":
            assert r.bath.weight == .25 and r.bath.energy == 0
        else:
            assert r.bath is None


def test_pole_matching_requires_one_unambiguous_inverse_per_declaration():
    p,q = z.Pole(0,1e-28),z.Pole(.01,1.)
    assert not z.separate_bath_poles([],[])
    r, = z.separate_bath_poles([p],[])
    assert r.bath.weight == p.weight and r.self_energy is None
    for a,b,t in [([], [p],0), ([p],[q],0), ([p,q],[p],.01), ([p],[p,q],.01),
                  ([p,p],[],0), ([p],[z.Pole(0,-1)],0), ([z.Pole(0,1j)],[],0), ([p],[],np.nan)]:
        with pytest.raises(ValueError):
            z.separate_bath_poles(a,b,t)


def test_recover_star_from_impurity_spectrum():
    # Diagonalize the entire one-particle Hamiltonian. Eliminating the
    # uncoupled bath sites instead gives their energies and |V_j|^2 directly.
    levels = np.array([-1.5, -.4, .11, .38, 1.7])
    v = np.array([.3, .15j, -.44, .17-.2j, .09])
    h = np.diag(np.r_[.25, levels]).astype(complex)
    h[0,1:], h[1:,0] = v, v.conj()
    e, u = np.linalg.eigh(h)
    spectrum = z.Spectrum(poles=[z.Pole(x, abs(a)**2) for x, a in zip(e[::-1], u[0,::-1])])
    poles = z.bath_poles(spectrum)
    # Input eigenvectors and eigenvalues have double precision accuracy.
    np.testing.assert_allclose([p.energy for p in poles], levels, atol=6e-15, rtol=0)
    np.testing.assert_allclose([p.weight for p in poles], abs(v)**2, atol=5e-15, rtol=0)
    bath = z.Spectrum(poles=poles)
    assert abs(bath.moment(0)-spectrum.moment_about(2,.25)) < 3e-15
    for w in (1e-4j, -.4+.2j, 1e5j):
        assert abs(bath(w)/z.lattice_hybridization(spectrum,w).value-1) < 3e-14


@pytest.mark.parametrize("p,center", [(1e-10, 0.), (1e-7, 1e8), (1-1e-7, -1e8)])
def test_residue_before_rounding_the_energy(p, center):
    # Evaluating G' at the rounded root instead loses up to 6% here.
    pole = z.bath_pole(dimer(p,center), center-1, center+1)
    assert pole.energy == (center-1)+2*p
    assert abs(pole.weight/(4*p*(1-p))-1) < 2e-15


def test_support_and_normalization():
    scaled = z.Spectrum(poles=[z.Pole(-1,.375), z.Pole(1,.125)])
    with pytest.raises(ValueError, match="unit weight"):
        z.bath_poles(scaled)
    pole = z.bath_poles(scaled, normalization_tolerance=.5)[0]
    assert pole.energy == .5 and pole.weight == .75
    with pytest.raises(RuntimeError, match="unresolved"):
        z.bath_poles(dimer(1e-9,1e8))
    with pytest.raises(ValueError):
        z.bath_pole(z.Spectrum([-1,1], [.5+.01j, .5-.01j]), 1, 2)
    with pytest.raises(ValueError):
        z.bath_pole(dimer(.5), -1, 1, np.nan)
    # Strong asymmetry can keep G negative over the whole gap.
    unbalanced = z.Spectrum([-2,-1,1,2], [.01,0,0,1.99])
    assert z.bath_pole(unbalanced, -1, 1) is None
    assert not z.bath_poles(unbalanced)
    # A tiny positive density still closes the gap. A level inside a
    # connected band does not create an extra gap.
    filled = z.Spectrum([-2,-1,1,2], [.75,1e-30,0,.75], [z.Pole(.25,.25)])
    with pytest.raises(ValueError, match="Continuum"):
        z.bath_pole(filled,-1,0)
    assert not z.bath_poles(filled)


def test_unresolved_soft_edge_is_not_a_pole():
    # A(E)=-E/2 on [-1,0] contributes exactly 1/2 to G(0), cancelling
    # the discrete contribution. Splitting the linear panel can leave
    # a rounding error whose sign would produce a spurious bath pole.
    for grid in ([-1,0], [-1,-.8125,0]):
        s = z.Spectrum(grid, [-e/2 for e in grid], [z.Pole(1.5,.75)])
        with pytest.raises(RuntimeError, match="gap boundary"):
            z.bath_poles(s)
        assert z.bath_pole(s, 1e-6, 1.5) is None


def test_logarithmic_edge_near_a_weak_pole():
    # G(x)=p log(1+1/x)+(1-p)/(x-1); prescribe the zero before shifting.
    x = 1e-6
    p = 1/(1+(1-x)*np.log1p(1/x))
    center = 1e8
    s = z.Spectrum([center-1,center], [p,p], [z.Pole(center+1,1-p)])
    pole, = z.bath_poles(s)
    assert pole.energy == center+x
    slope = p/x/(1+x)+(1-p)/(1-x)**2
    # The log magnifies the relative input error by about |log(x)|.
    assert abs(pole.weight*slope-1) < 1e-14


@pytest.mark.parametrize("method", [z.Interpolation.linear, z.Interpolation.steffen])
def test_bands_and_a_discrete_level(method):
    # t=|E|-1. At the inner edges the Steffen slope vanishes; at the
    # outer edges it equals the secant. Integrate both bands independently.
    linear = method == z.Interpolation.linear
    a, b = (.5, 1.) if linear else (.6, 1.2)
    s = z.Spectrum([-2,-1,1,2], [a,0,0,b], [z.Pole(3,.25)], method)
    poles = z.bath_poles(s)
    assert len(poles) == 2
    with mp.workdps(45):
        def integral(x, n):
            def f(t):
                density = t if linear else t*t*(2-t)
                return density*(a/(x+1+t)**n+b/(x-1-t)**n)
            return mp.quad(f, [0,1])+mp.mpf(".25")/(x-3)**n
        for pole, guess in zip(poles, (0, 2.5)):
            root = mp.findroot(lambda x: integral(x,1), guess)
            residue = 1/integral(root,2)
            # Several panels, evaluated on both sides of the series switch.
            assert abs(pole.energy-float(root)) < 2e-15
            assert abs(pole.weight/float(residue)-1) < 1e-14


def test_track_one_gap_across_paired_bins():
    p = np.array([.55, .65, .60, .70])
    center = np.array([.02, .03, -.01, 0.])
    out = z.jackknife_bath_pole(dimer, -.5, .5, p, center)
    def exact(q, m):
        return [m+2*q-1, 4*q*(1-q)]
    ref = np.array([exact(np.delete(p,i).mean(), np.delete(center,i).mean()) for i in range(len(p))])
    np.testing.assert_allclose(out.value, exact(p.mean(),center.mean()), rtol=0, atol=5e-16)
    np.testing.assert_allclose(out.replicas, ref, rtol=0, atol=5e-16)
    np.testing.assert_allclose(out.covariance(), (len(p)-1)*np.cov(ref.T, bias=True), rtol=2e-14)
    # The full mean has a pole at 0.25, but one replica leaves the window.
    with pytest.raises(ValueError, match="No isolated bath pole"):
        z.jackknife_bath_pole(dimer, .19, .29, p)
