"""Two-time conventions, finite windows and exact interacting post-quench evolution."""
import json
import numpy as np
import pytest
import zeleno as z


C = z.Component


def test_nonuniform_mesh_off_grid_center_and_causal_triangle():
    t = np.array([-1.,-.8,.25,.375,1.125,2.])
    x, y = t[:,None], t[None,:]
    lesser = 1j*(1+x+y)+(x-y)
    greater = lesser-1j+.25*(x-y)
    data = z.Keldysh(t,lesser,greater)
    tri = z.TwoTime(t,[(greater-lesser)[j:,j] for j in range(len(t))])
    for center in (-.9,-.8,0.,.375,.5,1.8):
        length = 2*min(center-t[0],t[-1]-center)
        l = data.wigner_trace(C.lesser,center)
        assert l.max_lag == length
        assert l.box_spacing == pytest.approx(np.pi/length)
        s = np.asarray(l.lag)
        np.testing.assert_allclose(l.values,1j*(1+2*center)+s,rtol=0,atol=2e-15)
        r = data.wigner_trace(C.retarded,center)
        a = data.wigner_trace(C.advanced,center)
        assert r.lag[0] == a.lag[-1] == 0.
        np.testing.assert_allclose(r.values,tri.wigner_trace(center).values,rtol=0,atol=2e-16)
        assert r.transform(0) == pytest.approx(-1j*length+length**2/8,abs=1e-15)
        assert a.transform(0) == pytest.approx(1j*length+length**2/8,abs=1e-15)
        for w in (-2.,0.,.7):
            g = data.wigner_trace(C.greater,center)
            assert r.transform(w)-a.transform(w) == pytest.approx(g.transform(w)-l.transform(w),abs=3e-15)
            assert a.transform(w) == pytest.approx(r.transform(w).conjugate(),abs=2e-15)


def test_stationary_samples_interpolate_in_lag_and_window_is_analytic():
    t = np.arange(9)/4
    phase = np.exp(-2j*(t[:,None]-t[None,:]))
    data = z.Keldysh(t,.25j*phase,-.75j*phase)
    for center in (.5,.625,.6875,.73):
        trace = data.wigner_trace(C.retarded,center)
        lag = np.arange(9)/4
        ref = np.interp(trace.lag,lag,-1j*np.exp(-2j*lag))
        np.testing.assert_allclose(trace.values,ref,rtol=0,atol=6e-16)
    # A sampled Hann would be identically zero at the outer knots here.
    trace = z.RelativeTime([-1.,0.,1.],[1.,1.,1.])
    for w in (0.,np.pi,2*np.pi,.23,-.5):
        expected = np.sinc(w/np.pi)+.5*(np.sinc(w/np.pi-1)+np.sinc(w/np.pi+1))
        assert trace.transform(w,z.TimeWindow.hann) == pytest.approx(expected,abs=4e-16)
    cut = z.RelativeTime([-.8,-.25,0.,.8],[.2,.75,1.,1.8]).truncated(.4)
    np.testing.assert_allclose(cut.values,[.6,.75,1.,1.4],rtol=0,atol=2e-16)
    report = z.diagnose_window(trace,[0.,1.],.5,.1,target_spacing=4.)
    assert report[0].status == z.Status.inconclusive and report[0].frequency == 0.
    assert report[0].value == 1. and report[1].status == z.Status.passed
    json.dumps(z.report_dict(report),allow_nan=False)


@pytest.mark.parametrize("interaction",[4.,-2.5])
def test_interacting_quench_from_exact_evolution(interaction):
    # Spinless dimer, initial state |10> (first mode occupied). Evolve
    # the operator in the entire Fock space, including the two-body sector.
    c = np.array([[0,1],[0,0]],complex)
    d = np.kron(c,np.eye(2))
    f = np.kron(np.diag([1.,-1.]),c)
    h = d.T@f+f.T@d+interaction*(d.T@d)@(f.T@f)
    e, v = np.linalg.eigh(h)
    center, w = .75, .37
    length = 2*center
    # Independent exact relative-time traces are i(cos s + cos 2T)/2
    # and -i exp(-i U s)(cos s - cos 2T)/2. Integrate their exponentials.
    def integral(freq, causal):
        if causal:
            return length*np.exp(.5j*freq*length)*np.sinc(freq*length/(2*np.pi))
        return 2*length*np.sinc(freq*length/np.pi)
    def exact(causal):
        def part(v, sign):
            return .5j*(.5*(integral(v-1,causal)+integral(v+1,causal))
                        + sign*np.cos(2*center)*integral(v,causal))
        return part(w,1), -part(w-interaction,-1)
    l, g = exact(False)
    lr, gr = exact(True)
    errors = []
    for n in (32,64,128):
        t = np.linspace(0,length,n+1)
        u = (v*np.exp(-1j*t[:,None,None]*e))@v.T
        a = u.conj().transpose(0,2,1)@d@u
        lesser = 1j*(a[:,:,2]@a[:,:,2].conj().T)
        greater = -1j*(a[:,2,:]@a[:,2,:].conj().T)
        data = z.Keldysh(t,lesser,greater)
        for i in (0,n//2,n):
            report = z.diagnose_equal_time(data,i,1e-14,np.cos(t[i])**2)
            assert all(p.status == z.Status.passed for p in report)
        assert data(C.retarded,0,n) == data(C.advanced,n,0) == 0
        assert data(C.keldysh,n,0) == pytest.approx(1j*np.cos(length),abs=1e-15)
        targets = {C.lesser:l,C.greater:g,C.retarded:gr-lr,C.keldysh:g+l}
        errors.append([abs(data.wigner_trace(k,center).transform(w)-ref) for k,ref in targets.items()])
    errors = np.array(errors)
    # Piecewise-linear interpolation error, not quadrature of the Fourier phase.
    assert np.all(errors[1:] < errors[:-1]/3.98)
    assert errors[-1].max() < 4e-4


def test_equal_time_bounds_and_boson_sign():
    y = np.ones((2,2))
    data = z.Keldysh([0.,1.],-2j*y,-3j*y,z.Statistics.boson)
    assert data.occupation(0) == 2.
    assert all(f.status == z.Status.passed for f in z.diagnose_equal_time(data,1,measured_occupation=2.))
    bad = z.Keldysh([0.,1.],(1+2j)*y,1j*y)
    assert all(f.status == z.Status.failed for f in z.diagnose_equal_time(bad,0))
    with pytest.raises(IndexError):
        bad(C.retarded,0,2)
    with pytest.raises(ValueError):
        z.Keldysh([0.,1.],y,[[0],[1]])
    with pytest.raises(ValueError):
        z.RelativeTime([-1.,.1,1.],[1.,1.,1.])
    with pytest.raises(ValueError):
        data.wigner_trace(C.lesser,0.)


@pytest.mark.parametrize("statistics",[z.Statistics.fermion,z.Statistics.boson])
def test_equilibrium_detailed_balance_and_violations(statistics):
    # Build via detailed balance, including zero and the frozen tails.
    w = np.array([-1000.,-1.,0.,.25,1000.])
    sign = 1 if statistics == z.Statistics.fermion else -1
    greater = -1j*np.exp(np.minimum(w,0.))
    lesser = sign*1j*np.exp(np.minimum(-w,0.))
    retarded = (greater-lesser)/2
    report = z.diagnose_fdt(w,retarded,lesser,greater,1.,statistics,1e-15)
    assert all(p.status == z.Status.passed for p in report)
    lesser[3] += .2j
    greater[3] += .2j
    report = z.diagnose_fdt(w,retarded,lesser,greater,1.,statistics)
    assert report[0].status == z.Status.passed
    assert report[-1].status == z.Status.failed and report[-1].frequency == .25
    with pytest.raises(ValueError):
        z.diagnose_fdt(w,retarded,lesser,greater,0.,statistics)
