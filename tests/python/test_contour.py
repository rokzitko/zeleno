"""Langreth rules, one-sided contour limits and exact initial-state quenches."""
import numpy as np
import pytest
import zeleno as z


C = z.Component


def samples(a, component):
    n = len(a.times)
    return np.array([[a(component,i,j) for j in range(n)] for i in range(n)])


def level(t, energy, f, tau=None, initial=None, coupling=1., before=1.):
    u = coupling*np.exp(-1j*energy*t)
    phase = np.outer(u,u.conj())
    l, g = 1j*f, -1j*(1-f)
    data = z.Keldysh(t,l*phase,g*phase)
    if tau is None:
        return z.Contour(data)
    a = before*np.exp(-initial*tau)
    b = np.conj(before)*np.exp(initial*tau)
    dt = tau[:,None]-tau[None,:]
    vertical = np.where(dt >= 0,g,l)*np.outer(a,b)
    branch = z.ImaginaryBranch(tau,l*np.outer(u,b),g*np.outer(a,u.conj()),vertical,l*a*b)
    return z.Contour(data,branch)


def test_volterra_implicit_step_on_nonuniform_mesh():
    errors = []
    for n in (16,32,64):
        t = np.linspace(0,1,n+1)**1.4
        x = z.TwoTime(t,[np.ones(n+1-j) for j in range(n+1)])
        a = z.volterra(x,x)
        errors.append(abs(a(n,0)-np.e))
        assert a(n,n) == 1 and a(0,n) == 0
        assert a(n,n//2).real == pytest.approx(np.exp(1-t[n//2]),rel=.002)
    assert np.all(np.array(errors[1:]) < np.array(errors[:-1])/3.97)
    x = z.TwoTime([0.,2.],[[1.,1.],[1.]])
    with pytest.raises(ValueError,match="Singular"):
        z.volterra(x,x)


def test_langreth_order_and_vertical_jump_with_constant_propagators():
    t = np.array([-.2,.2,.7])
    tau = np.array([0.,.3,1.])
    a = level(t,0.,.25,tau,0.)
    b = level(t,0.,.75,tau,0.)
    p = z.langreth(a,b)
    l = .75*(t[:,None]-t[0])-.25*(t[None,:]-t[0])-.0625j
    np.testing.assert_allclose(samples(p.real,C.lesser),l,atol=2e-16,rtol=0)
    np.testing.assert_allclose(samples(p.real,C.greater),l-(t[:,None]-t[None,:]),atol=3e-16,rtol=0)
    # Separate the three intervals at tau and tau' explicitly.
    for i,x in enumerate(tau):
        for j,y in enumerate(tau):
            ref = -.5625j*min(x,y)+.1875j*abs(x-y)-.0625j*(1-max(x,y))
            assert abs(p.branch.vertical[i][j]-ref) < 1e-16
        assert p.branch.minus[i] == p.branch.vertical[i][i]
    with pytest.raises(ValueError):
        z.langreth(a,z.Contour(a.real))
    with pytest.raises(ValueError):
        z.Contour(a.real,z.ImaginaryBranch([0.,1.],[],[],[],[]))


def test_dimer_coupling_quench_and_memory_drift():
    # Projection of a two-level resolvent with a suddenly switched-on bath.
    h = np.array([[-.3,.7j],[-.7j,.5]])
    e,v = np.linalg.eigh(h)
    errors = []
    for n in (18,36,72):
        t = 2*np.linspace(0,1,n+1)**1.2
        u = ((v*np.exp(-1j*t[:,None,None]*e))@v.conj().T)[:,0,:]
        g0 = level(t,-.3,.8)
        sigma = level(t,.5,.1,coupling=.7j)
        out = z.contour_dyson(g0,sigma)
        less = 1j*(u*[.8,.1])@u.conj().T
        greater = -1j*(u*[.2,.9])@u.conj().T
        errors.append([abs(samples(out.real,x)-ref).max() for x,ref in ((C.lesser,less),(C.greater,greater))])
    errors = np.array(errors)
    assert np.all(errors[1:] < errors[:-1]/3.94)
    assert errors[-1].max() < 3e-4
    assert out.branch is None
    for cutoff, status in ((2.,z.Status.passed),(.35,z.Status.inconclusive)):
        short = z.contour_dyson(g0,z.truncate_memory(sigma,cutoff))
        report = z.diagnose_memory(out,short,1e-4)
        assert all(r.status == status for r in report)
        diff = max(abs(out.real.occupation(i)-short.real.occupation(i)) for i in range(n+1))
        assert report[-1].value == pytest.approx(diff,abs=1e-15)


@pytest.mark.parametrize("final",[1.4,-1.7])
def test_correlated_hubbard_atom_from_full_fock_space(final):
    # H=U(n_up-1/2)(n_down-1/2). At half filling the exact contour
    # self-energy is (U(z)/2) g_zero(z,z') (U(z')/2).
    initial, beta = 1.1, 2.5
    h = np.array([.25,-.25,-.25,.25])
    p = np.exp(-beta*initial*h)
    rho = np.diag(p/p.sum())
    c = np.kron([[0.,1.],[0.,0.]],np.eye(2))
    errors = []
    for n in (12,24,48):
        t = np.linspace(0.,1.7,n+1)
        tau = beta*np.linspace(0.,1.,n+3)**1.1
        bare = level(t,0.,.5,tau,0.)
        sigma = level(t,0.,.5,tau,0.,final/2,initial/2)
        result = z.contour_dyson(bare,sigma)
        # Evolve both operators and take the thermal trace without using
        # a spectral or self-energy representation for the reference.
        def op(time,interaction,d):
            return d*np.exp(1j*time[:,None,None]*interaction*(h[:,None]-h[None,:]))
        a = op(t,final,c)
        ad = op(t,final,c.T)
        m = op(-1j*tau,initial,c)
        md = op(-1j*tau,initial,c.T)
        def lesser(x,y):
            return 1j*np.einsum("jab,iba->ij",rho@y,x)
        def greater(x,y):
            return -1j*np.einsum("iab,jba->ij",rho@x,y)
        ref = np.where(tau[:,None] >= tau[None,:],greater(m,md),lesser(m,md))
        b = result.branch
        err = [abs(actual-target).max() for actual,target in [
            (samples(result.real,C.lesser),lesser(a,ad)),(samples(result.real,C.greater),greater(a,ad)),
            (b.vertical,ref),(b.left,greater(m,ad)),(b.right,lesser(a,md))]]
        errors.append(err)
        np.testing.assert_allclose(np.diag(b.vertical)-b.minus,-1j,atol=1e-15,rtol=0)
    errors = np.array(errors)
    assert np.all(errors[1:] < errors[:-1]/3.3)
    assert errors[-1].max() < 4e-4
    disconnected = z.contour_dyson(z.Contour(bare.real),z.Contour(sigma.real))
    assert abs(disconnected.real(C.lesser,n,0)-lesser(a,ad)[n,0]) > .1
